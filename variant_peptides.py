#!/usr/bin/env python3
"""Peptides that span a somatic variant, from a per-sample VCF.

    python variant_peptides.py \
        --vcf           sample1.vcf \
        --reference-gtf gencode.v4x.annotation.gtf.gz \
        --genome        GRCh38.primary_assembly.genome.fa.gz \
        --proteome      UP000005640_9606.fasta.gz \
        --sixframe-fasta reference_transcripts.fa.gz \
        --alleles       "HLA-A*02:01" \
        --out           candidates_variant.tsv

The fourth novel class. The other three come from the GTF: a junction the
annotation does not have, a transcript that overlaps no reference gene, an ORF
in a transcript with no annotated protein. This one comes from the VCF: the
reference CDS is correct, and the peptide is novel because the sample's DNA is
not the reference's.

What it does, one variant at a time:

  1. Find every reference transcript whose CDS contains the variant.
  2. Rebuild that CDS from the genome, splice it, put it on the transcript's
     strand, and check that the REF allele is actually there. A mismatch means
     the VCF and the genome are different builds, and the variant is skipped
     and counted rather than silently mistranslated.
  3. Substitute the ALT allele and translate to the first stop.
  4. Emit every k-mer that overlaps the changed residues. For a frameshift
     that is every residue from the variant to the new stop, which is the
     whole point of a frameshift: the downstream sequence is novel protein,
     not one changed amino acid.
  5. Drop anything that exists in the reference proteome or in a six-frame
     translation of the reference transcripts. That is what removes
     synonymous changes, variants that recreate another gene's sequence, and
     peptides that sit far enough from the variant to be reference anyway.

Rows come out with the same columns as novel_peptides.py, so run_pipeline.py
can concatenate the two and rank them together.
"""
from __future__ import annotations

import argparse
import csv
import os
import sys
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

from novel_peptides import (AA, genomic_to_tx, grep_hits, load_genome,  # noqa: E402
                            opener, read_gtf_exons, revcomp, sixframe_hits,
                            translate)


def log(*m):
    print(*m, file=sys.stderr)


def read_vcf(path, sample=None, keep_filtered=False):
    """-> ([(chrom, pos, ref, alt, vid)], sample_name, counts)

    pos is the 1-based VCF position. Multi-allelic ALTs are split. Symbolic
    alleles (<DEL>, breakends) are counted and skipped: they describe an event
    whose sequence the VCF does not give, so there is nothing to translate.
    """
    out, counts = [], defaultdict(int)
    samples, used = [], sample
    with opener(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith("##"):
                continue
            if line.startswith("#CHROM"):
                f = line.split("\t")
                samples = f[9:] if len(f) > 9 else []
                if samples:
                    if sample and sample not in samples:
                        sys.exit(f"{path}: no sample column named {sample!r}. "
                                 f"This file has: {', '.join(samples)}")
                    if not sample:
                        if len(samples) > 1:
                            sys.exit(
                                f"{path} has {len(samples)} samples "
                                f"({', '.join(samples)}). This class is "
                                f"per-sample: pass --sample NAME to say whose "
                                f"variants to translate.")
                        used = samples[0]
                continue
            if not line:
                continue
            f = line.split("\t")
            if len(f) < 5:
                continue
            chrom, pos, vid, ref, alts = f[0], f[1], f[2], f[3], f[4]
            flt = f[6] if len(f) > 6 else "."
            if not keep_filtered and flt not in (".", "", "PASS"):
                counts["filtered out"] += 1
                continue
            if used and samples:
                gt = ""
                fmt = f[8].split(":") if len(f) > 8 else []
                col = f[9 + samples.index(used)] if len(f) > 9 + samples.index(used) else ""
                if "GT" in fmt:
                    gt = col.split(":")[fmt.index("GT")]
                if gt and set(gt.replace("|", "/").split("/")) <= {"0", "."}:
                    counts[f"not called in {used}"] += 1
                    continue
            try:
                p = int(pos)
            except ValueError:
                continue
            for alt in alts.split(","):
                if not alt or alt[0] in "<[]" or "." == alt:
                    counts["symbolic or missing ALT"] += 1
                    continue
                if set(ref.upper()) - set("ACGTN") or set(alt.upper()) - set("ACGTN"):
                    counts["non-nucleotide allele"] += 1
                    continue
                out.append((chrom, p, ref.upper(), alt.upper(),
                            vid if vid not in (".", "") else f"{chrom}:{p}"))
    return out, used, counts


def cds_of(d, genome):
    """The spliced CDS of a transcript, 5'->3' on its own strand, or None."""
    chrom = d["chrom"]
    if chrom not in genome:
        return None
    seq = "".join(genome[chrom][s - 1:e] for s, e in d["exons"]).upper()
    return revcomp(seq) if d["strand"] == "-" else seq


def apply_variant(seq, off, ref, alt, strand):
    """-> mutant sequence, or None if the REF allele is not where it should be.

    `off` is the transcript offset of the first base of REF on the
    transcript's own strand, so on the minus strand the alleles are reverse
    complemented and the offset was taken from the other end of REF.
    """
    r = revcomp(ref) if strand == "-" else ref
    a = revcomp(alt) if strand == "-" else alt
    if off < 0 or off + len(r) > len(seq):
        return None
    if seq[off:off + len(r)] != r:
        return None
    return seq[:off] + a + seq[off + len(r):]


def variant_offset(exons, chrom, pos, ref, strand):
    """Transcript offset of the first REF base on the transcript's strand."""
    first, last = pos, pos + len(ref) - 1
    o1 = genomic_to_tx(exons, first, strand)
    o2 = genomic_to_tx(exons, last, strand)
    if o1 is None or o2 is None:
        return None
    off = min(o1, o2)
    # A variant whose REF span is broken by an intron is not a contiguous
    # stretch of the CDS, so substituting into the spliced sequence would be
    # wrong. abs(o1 - o2) == len(ref) - 1 only when it is contiguous.
    if abs(o1 - o2) != len(ref) - 1:
        return None
    return off


def peptides_for_variant(d, transcript, chrom, pos, ref, alt, vid, genome,
                         lengths, flank_width, patient, alleles, orfs):
    """Rows for one variant in one transcript. -> (rows, reason_if_empty)"""
    seq = cds_of(d, genome)
    if not seq:
        return [], "chromosome not in the genome FASTA"
    off = variant_offset(d["exons"], chrom, pos, ref, d["strand"])
    if off is None:
        return [], "not inside this CDS, or split by an intron"
    mut_nt = apply_variant(seq, off, ref, alt, d["strand"])
    if mut_nt is None:
        return [], "REF allele does not match the genome"

    shift = (len(alt) - len(ref)) % 3
    prot = translate(mut_nt)
    stop = prot.find("*")
    prot = prot[:stop] if stop != -1 else prot
    first_aa = off // 3
    if first_aa >= len(prot):
        # The change is downstream of a stop the variant itself created, or
        # the transcript was already truncated. Nothing is translated.
        return [], "variant falls after the stop codon of the mutant protein"
    if shift:
        kind, last_aa = "frameshift", len(prot) - 1
    else:
        kind = "inframe_indel" if len(ref) != len(alt) else "substitution"
        last_aa = (off + max(len(alt), 1) - 1) // 3
        last_aa = min(last_aa, len(prot) - 1)

    oid = f"{transcript}|{vid}|{ref}>{alt}"
    orfs[oid] = prot
    rows = []
    for L in lengths:
        # Every window that touches a changed residue, and no others.
        lo = max(0, first_aa - L + 1)
        hi = min(len(prot) - L, last_aa)
        for start in range(lo, hi + 1):
            pep = prot[start:start + L]
            if len(pep) < L or set(pep) - AA:
                continue
            rows.append({
                "sample_id": patient, "peptide": pep, "hla_allele": alleles,
                "gene": d["gene"], "tpm": "", "origin": "novel_variant",
                "transcript": transcript, "chrom": chrom,
                "junction": f"{chrom}:{pos}{ref}>{alt}",
                "strand": d["strand"], "frame": "",
                "frame_support": kind,
                "biotype": d.get("biotype", ""),
                "n_flank": prot[max(0, start - flank_width):start],
                "c_flank": prot[start + L:start + L + flank_width],
                "junction_offset_in_peptide": first_aa - start
                                              if start <= first_aa < start + L else "",
                "orf_id": oid})
    return rows, "" if rows else "no window of the requested lengths fits"


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--vcf", required=True,
                    help="per-sample VCF (plain or .gz) of somatic variants")
    ap.add_argument("--sample",
                    help="which sample column to read, for a multi-sample "
                         "VCF. Variants genotyped 0/0 or ./. in that sample "
                         "are skipped.")
    ap.add_argument("--keep-filtered", action="store_true",
                    help="translate variants whose FILTER is not PASS as "
                         "well (default: only PASS and '.')")
    ap.add_argument("--reference-gtf", required=True,
                    help="GENCODE/Ensembl annotation, for the CDS")
    ap.add_argument("--genome", required=True,
                    help="genome FASTA matching the VCF's coordinates")
    ap.add_argument("--proteome", help="reference proteome FASTA for the "
                                       "novelty check")
    ap.add_argument("--sixframe-fasta",
                    help="reference transcript nucleotide FASTA. With it the "
                         "novelty check is against six-frame translations as "
                         "well as the proteome.")
    ap.add_argument("--reference-check", default="proteome",
                    choices=["none", "proteome", "sixframe"],
                    help="proteome: drop peptides present in the reference "
                         "proteome. sixframe: also look them up in a "
                         "six-frame translation of the reference "
                         "transcripts, and RECORD the hit in the "
                         "in_reference_sixframe column rather than dropping "
                         "it. See --drop-sixframe.")
    ap.add_argument("--drop-sixframe", action="store_true",
                    help="drop the six-frame hits instead of recording "
                         "them. Off by default, and deliberately: a "
                         "variant frameshift's novel tail IS an alternative "
                         "frame of "
                         "the reference transcript, so it is found by a "
                         "six-frame search every time. Dropping those "
                         "removes exactly the peptides this class exists to "
                         "find. The reason nothing translates that frame in "
                         "a normal cell is that no normal cell carries the "
                         "frameshift.")
    ap.add_argument("--lengths", default="9")
    ap.add_argument("--alleles", default="")
    ap.add_argument("--sample-id", "--patient", dest="patient", default="",
                    help="label written to every row (default: the sample "
                         "name from the VCF)")
    ap.add_argument("--expression",
                    help="TSV with gene_symbol and tpm, to fill the tpm "
                         "column")
    ap.add_argument("--flank-width", type=int, default=8)
    ap.add_argument("--out", default="candidates_variant.tsv")
    ap.add_argument("--orf-fasta",
                    help="write the mutant protein of every surviving "
                         "variant, for the signal-peptide and ERAP1 steps")
    ap.add_argument("--report", default="")
    a = ap.parse_args()

    lengths = sorted({int(x) for x in a.lengths.split(",")})
    variants, sample, vcounts = read_vcf(a.vcf, a.sample, a.keep_filtered)
    patient = a.patient or sample or ""
    log(f"{len(variants):,} usable variants in {a.vcf}"
        + (f" (sample {sample})" if sample else ""))
    for k, v in sorted(vcounts.items()):
        log(f"  {v:,} skipped: {k}")
    if not variants:
        sys.exit("no usable variants: nothing to translate")

    cds = read_gtf_exons(a.reference_gtf, feature="CDS")
    log(f"{len(cds):,} transcripts with a CDS in {a.reference_gtf}")
    if not cds:
        sys.exit(f"{a.reference_gtf} has no CDS features, so no variant can "
                 f"be placed in a reading frame. Give the reference "
                 f"annotation here, not an assembly.")

    # index CDS transcripts by chromosome for a linear scan per variant
    by_chrom = defaultdict(list)
    for t, d in cds.items():
        if d["exons"]:
            by_chrom[d["chrom"]].append(
                (d["exons"][0][0], d["exons"][-1][1], t, d))
    for v in by_chrom.values():
        v.sort()

    chroms = {c for c, *_ in variants}
    missing = chroms - set(by_chrom)
    if missing and all(c not in by_chrom for c in chroms):
        sys.exit(f"none of the VCF's chromosomes appear in the annotation "
                 f"({', '.join(sorted(chroms))} versus "
                 f"{', '.join(sorted(by_chrom))}). This is usually 'chr1' "
                 f"versus '1': make the two agree.")
    genome = load_genome(a.genome, chroms & set(by_chrom))

    rows, orfs, reasons, hit = [], {}, defaultdict(int), 0
    for chrom, pos, ref, alt, vid in variants:
        n_before = len(rows)
        for lo, hi, t, d in by_chrom.get(chrom, ()):
            if pos < lo or pos > hi:
                continue
            r, why = peptides_for_variant(d, t, chrom, pos, ref, alt, vid,
                                          genome, lengths, a.flank_width,
                                          patient, a.alleles, orfs)
            rows += r
            if why:
                reasons[why] += 1
        if len(rows) > n_before:
            hit += 1
    log(f"{hit:,} variants fell in a CDS and were translated")
    for k, v in sorted(reasons.items()):
        log(f"  {v:,} transcript/variant pairs skipped: {k}")
    log(f"{len(rows):,} peptides before deduplication")

    seen, uniq = set(), []
    for r in rows:
        k = (r["peptide"], r["junction"])
        if k not in seen:
            seen.add(k)
            uniq.append(r)
    rows = uniq
    log(f"{len(rows):,} unique peptides before the novelty check")
    if not rows:
        sys.exit("no variant peptides were produced. The commonest causes "
                 "are a VCF of non-coding variants and a chromosome naming "
                 "mismatch; the counts above say which.")

    n_pre = len(rows)
    dropped, sixframe = set(), set()
    if a.reference_check != "none":
        if not a.proteome:
            sys.exit("--reference-check needs --proteome")
        peps = sorted({r["peptide"] for r in rows})
        log(f"novelty check against the proteome ({len(peps):,} peptides) …")
        hits = grep_hits(peps, a.proteome, protein=True)
        log(f"  {len(hits):,} found in the reference proteome "
            f"(synonymous changes and reference-identical windows)")
        if a.reference_check == "sixframe":
            if not a.sixframe_fasta:
                sys.exit("--reference-check sixframe needs --sixframe-fasta")
            remaining = [p for p in peps if p not in hits]
            log(f"six-frame check of {a.sixframe_fasta} "
                f"({len(remaining):,} still standing) …")
            sixframe = sixframe_hits(remaining, a.sixframe_fasta)
            log(f"  {len(sixframe):,} also occur in a six-frame translation "
                f"of the reference transcripts")
            if a.drop_sixframe:
                log("  --drop-sixframe: dropping them")
                hits |= sixframe
            else:
                log("  recorded in in_reference_sixframe, not dropped: a "
                    "frameshift tail is an alternative frame of the "
                    "reference by construction, so dropping those would "
                    "remove the peptides this class exists to find")
        dropped = hits
        rows = [r for r in rows if r["peptide"] not in hits]
        for r in rows:
            r["in_reference_sixframe"] = ("yes" if r["peptide"] in sixframe
                                          else "")
    log(f"{len(rows):,} peptides survive as genuinely novel")

    tpm = {}
    if a.expression:
        with open(a.expression) as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                try:
                    v = float(r.get("tpm", ""))
                except (TypeError, ValueError):
                    continue
                g = (r.get("gene_symbol") or "").strip()
                if g:
                    tpm[g] = max(v, tpm.get(g, 0.0))

    fields = ["sample_id", "peptide", "hla_allele", "gene", "tpm", "origin",
              "transcript", "chrom", "junction", "strand", "frame",
              "frame_support", "biotype", "n_flank", "c_flank",
              "junction_offset_in_peptide", "orf_id",
              "in_reference_sixframe"]
    with open(a.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, delimiter="\t", fieldnames=fields,
                           extrasaction="ignore", lineterminator="\n")
        w.writeheader()
        for r in rows:
            r["tpm"] = tpm.get(r["gene"], "")
            w.writerow(r)
    log(f"wrote {a.out} ({len(rows):,} rows)")

    if a.orf_fasta:
        kept = {r["orf_id"] for r in rows if r.get("orf_id")}
        with open(a.orf_fasta, "w") as fh:
            for oid in sorted(kept):
                s = orfs.get(oid)
                if not s:
                    continue
                fh.write(f">{oid}\n")
                for i in range(0, len(s), 60):
                    fh.write(s[i:i + 60] + "\n")
        log(f"wrote {a.orf_fasta} ({len(kept):,} mutant proteins)")

    if a.report:
        with open(a.report, "w") as fh:
            fh.write(f"VCF: {a.vcf}\nsample: {sample or '(none in file)'}\n")
            fh.write(f"reference GTF: {a.reference_gtf}\n")
            fh.write(f"usable variants: {len(variants):,}\n")
            for k, v in sorted(vcounts.items()):
                fh.write(f"  skipped, {k}: {v:,}\n")
            fh.write(f"variants translated in at least one CDS: {hit:,}\n")
            for k, v in sorted(reasons.items()):
                fh.write(f"  transcript/variant pairs skipped, {k}: {v:,}\n")
            for k in ("substitution", "inframe_indel", "frameshift"):
                fh.write(f"surviving {k} peptides: "
                         f"{sum(1 for r in rows if r['frame_support'] == k):,}\n")
            fh.write(f"peptides before the novelty check: {n_pre:,}\n")
            fh.write(f"dropped as present in the reference: {len(dropped):,}\n")
            fh.write(f"surviving: {len(rows):,}\n")
            fh.write(f"novelty check: {a.reference_check}\n")
            fh.write(f"also present in a six-frame translation of the "
                     f"reference, recorded not dropped: "
                     f"{sum(1 for r in rows if r.get('in_reference_sixframe')):,}"
                     f"\n")
        log(f"wrote {a.report}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
