#!/usr/bin/env python3
"""Find peptides from transcription absent from a reference annotation.

Two classes of novelty, from one assembled GTF:

  novel_junction     a splice junction (donor, acceptor) in your GTF that no
                     reference transcript contains. Peptides are emitted only
                     if they STRADDLE the new junction; anything lying inside
                     a single exon is ordinary reference sequence.
  unannotated        a transcript in your GTF that overlaps no reference EXON:
                     intergenic, inside an intron, or a retained intron
                     on either strand. There is no annotated frame to inherit,
                     so every open reading frame is called de novo and all of
                     its k-mers are candidates. Treat these as hypotheses:
                     an unannotated ORF is not a known protein.

    python novel_peptides.py \
        --gtf        assembled.gtf \
        --reference-gtf gencode.v4x.annotation.gtf.gz \
        --genome     GRCh38.primary_assembly.genome.fa.gz \
        --out        novel_candidates.tsv

The output is the input format of rank_candidates.py, so the two chain:

    python rank_candidates.py --input junction_candidates.tsv --out-dir results

What it does, in order:

1. Reads exon coordinates from both GTFs and turns each transcript into its
   ordered list of introns. An intron is (chrom, donor, acceptor, strand) in
   genomic coordinates, which is the identity of a junction. A junction in
   your GTF that is in no reference transcript is novel.
2. For every transcript carrying at least one novel junction, splices the
   exons out of the genome and translates it in all three frames, keeping in
   each the stop-bounded ORF that covers the junction. All three are kept on
   purpose: a junction that shifts the frame produces peptides from a reading
   frame the reference never uses, and those are exactly the ones worth
   having. Each row carries frame_support, which says whether that ORF agrees
   with the reference CDS frame (reference_cds), disagrees with it (alt_frame)
   or could not be checked (unknown). --in-frame-only keeps the first kind
   alone.
3. Emits every k-mer that **crosses** the junction in protein coordinates. A
   peptide that lies entirely inside one exon is not junction-derived and is
   dropped: it would be an ordinary peptide the reference already contains.
4. For transcripts that overlap no reference gene at all, calls ORFs de novo
   in three frames (six if the assembly left the strand as "."), keeps those
   of at least --min-orf-aa residues, and tiles every k-mer.
5. Records the residues flanking each peptide in its ORF as n_flank and
   c_flank. These feed MHCflurry's with-flanks antigen-processing model, which
   is what decides whether the peptide can be cut out of its precursor at all.
   A junction peptide can be a flawless binder and never be liberated by the
   proteasome; without flanks that question is not being asked.
6. Checks each surviving peptide against the reference and drops anything
   found there. See --reference-check.

What it does NOT do, and you should know before you trust the output:

- It does not filter against normal-tissue junctions. A junction absent from
  GENCODE can still be ordinary splicing that happens in every cell and simply
  is not annotated. Pass --known-junctions with a file of junctions seen in
  normal tissue (GTEx, or your own normals) to subtract them. Without that
  file this reports NOVEL junctions, not TUMOUR-SPECIFIC ones, and the
  difference matters enormously for a vaccine target.
- For an unannotated ORF it says nothing about whether the ORF is really
  translated. Ribo-seq, not this script, answers that. The cleavage and
  abundance terms downstream are the only filter on plausibility here, and a
  random ORF has had no selection at all for being processable.
- It does not check nonsense-mediated decay, and does not verify the junction
  is supported by enough reads. Do that in your assembler.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import os
import re
import shutil
import subprocess
import sys
import tempfile
from collections import defaultdict

AA = set("ACDEFGHIKLMNPQRSTVWY")
CODONS = {}
_B = "TCAG"
_AAS = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
for _i, _a in enumerate(_AAS):
    CODONS["".join((_B[_i // 16], _B[_i // 4 % 4], _B[_i % 4]))] = _a
COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def opener(path):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path)


def translate(nt: str) -> str:
    nt = nt.upper()
    return "".join(CODONS.get(nt[i:i + 3], "X") for i in range(0, len(nt) - 2, 3))


def revcomp(s: str) -> str:
    return s.translate(COMP)[::-1]


def read_gtf_exons(path, feature="exon"):
    """-> {transcript_id: {'chrom','strand','gene','exons':[(start,end)...]}}"""
    tx = {}
    tid_re = re.compile(r'transcript_id "([^"]+)"')
    gid_re = re.compile(r'gene_name "([^"]+)"')
    gid2_re = re.compile(r'gene_id "([^"]+)"')
    # GENCODE writes gene_type/transcript_type, Ensembl gene_biotype. The
    # TRANSCRIPT's own type is what every biotype flag here documents, and the
    # two differ for most of the annotation: GENCODE v34 has 84,068
    # protein_coding transcripts but 153,435 transcripts of protein_coding
    # GENES, the rest of them retained introns, NMD isoforms and processed
    # transcripts. One regex with all four spellings in it picks whichever
    # attribute comes FIRST in the line, which for GENCODE is gene_type, so
    # "protein_coding" used to mean "any isoform of a coding gene". Ask for
    # the transcript's type first and fall back to the gene's only when the
    # GTF does not carry one. An empty string means the GTF does not say.
    bt_re = re.compile(r'(?:transcript_type|transcript_biotype) "([^"]+)"')
    gbt_re = re.compile(r'(?:gene_type|gene_biotype) "([^"]+)"')
    with opener(path) as fh:
        for line in fh:
            if not line or line[0] == "#":
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] != feature:
                continue
            m = tid_re.search(f[8])
            if not m:
                continue
            t = m.group(1)
            d = tx.get(t)
            if d is None:
                g = gid_re.search(f[8]) or gid2_re.search(f[8])
                b = bt_re.search(f[8])
                gb = gbt_re.search(f[8])
                d = tx[t] = {"chrom": f[0], "strand": f[6],
                             "gene": g.group(1) if g else t, "exons": [],
                             "biotype": (b or gb).group(1) if (b or gb)
                             else "",
                             "gene_biotype": gb.group(1) if gb else ""}
            d["exons"].append((int(f[3]), int(f[4])))
    for d in tx.values():
        d["exons"].sort()
    return tx


def introns_of(d):
    """Genomic (donor_end, acceptor_start) pairs, 1-based inclusive exon coords."""
    ex = d["exons"]
    return [(ex[i][1], ex[i + 1][0]) for i in range(len(ex) - 1)]


def junction_set(tx):
    s = set()
    for d in tx.values():
        for a, b in introns_of(d):
            s.add((d["chrom"], a, b, d["strand"]))
    return s


def read_junction_file(path, coords="intron1"):
    """Junctions to subtract, converted to this module's internal convention.

    Internally a junction is (chrom, last base of the upstream exon, first
    base of the downstream exon, strand), 1-based, because that is what falls
    out of a GTF's exon coordinates.

    Everything else uses one of two other conventions, and getting this wrong
    is silent: no junction matches, nothing is subtracted, and the output
    looks tumour-specific when it is not. So the convention is explicit.

      intron1  1-based first and last base of the INTRON. STAR's SJ.out.tab,
               regtools, and the GTEx junction tables. Default.
      bed      0-based half-open interval over the intron, as a BED file.
      exon     already this module's convention; passed through.

    Chromosome naming is normalised both ways, so a file using "1" matches a
    GTF using "chr1" and the other way round.
    """
    out = set()
    with opener(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith(("#", "track", "chrom",
                                                    "Name\t")):
                continue
            f = re.split(r"[\t ,]+", line.strip())
            if len(f) < 3:
                continue
            try:
                x, y = int(f[1]), int(f[2])
            except ValueError:
                continue
            if coords == "intron1":
                donor, acceptor = x - 1, y + 1
            elif coords == "bed":
                donor, acceptor = x, y + 1
            else:
                donor, acceptor = x, y
            st = f[3] if len(f) > 3 and f[3] in "+-" else None
            chroms = {f[0]}
            chroms.add(f[0][3:] if f[0].startswith("chr") else "chr" + f[0])
            for c in chroms:
                for s in (("+", "-") if st is None else (st,)):
                    out.add((c, donor, acceptor, s))
    return out


def load_genome(path, wanted):
    seqs, name, buf = {}, None, []
    with opener(path) as fh:
        for line in fh:
            if line[0] == ">":
                if name and name in wanted:
                    seqs[name] = "".join(buf)
                name = line[1:].split()[0]
                buf = []
            else:
                buf.append(line.strip())
        if name and name in wanted:
            seqs[name] = "".join(buf)
    return seqs


def orfs_covering(prot_frames, idx_nt, lengths):
    """Pick the ORF in each frame that spans the junction nucleotide index.

    Yields (frame, orf, index_within_orf, hybrid). `hybrid` says whether the
    junction falls inside a codon rather than between two. It decides what it
    means for a peptide to span the junction:

      hybrid  the residue at that index is encoded partly by each exon, so a
              peptide containing it is junction-derived on its own.
      not     the junction sits cleanly between codons, so a peptide has to
              contain the residue on BOTH sides of it. A peptide that starts
              exactly at the junction lies wholly in the downstream exon and
              is ordinary reference sequence, not a neojunction peptide.
    """
    out = []
    for frame, prot in prot_frames:
        rem = idx_nt - frame
        if rem < 0:
            continue
        pos = rem // 3                        # protein index of the junction
        hybrid = (rem % 3) != 0
        if pos >= len(prot):
            continue
        left = prot.rfind("*", 0, pos) + 1
        right = prot.find("*", pos)
        right = len(prot) if right == -1 else right
        seg = prot[left:right]
        if not seg:
            continue
        out.append((frame, seg, pos - left, hybrid))
    return out


def genomic_to_tx(exons, pos, strand):
    """Genomic coordinate -> offset in the spliced transcript, or None.

    Exons are 1-based inclusive and sorted ascending. On the minus strand the
    transcript runs the other way, so the offset is counted from the far end.
    """
    off, total = None, 0
    for s_, e_ in exons:
        if s_ <= pos <= e_:
            off = total + (pos - s_)
        total += e_ - s_ + 1
    if off is None:
        return None
    return off if strand != "-" else total - 1 - off


def cds_starts_by_gene(path):
    """-> {gene_name: [(chrom, strand, genomic_first_coding_base), ...]}

    The first coding base is the lowest CDS coordinate on the plus strand and
    the highest on the minus strand. Transcripts with no CDS contribute
    nothing, which is why a StringTie assembly alone leaves frame unknown.
    """
    cds = read_gtf_exons(path, feature="CDS")
    out = defaultdict(set)
    for d in cds.values():
        if not d["exons"]:
            continue
        pos = d["exons"][0][0] if d["strand"] != "-" else d["exons"][-1][1]
        out[d["gene"]].add((d["chrom"], d["strand"], pos))
    return {g: sorted(v) for g, v in out.items()}


def frame_from_reference(d, ref_cds):
    """The reading frame of this transcript, borrowed from the reference CDS.

    Takes the reference start codon of the same gene, maps it into this
    transcript's spliced coordinates, and returns offset % 3. Returns None
    when the gene has no annotated CDS, or when the start codon falls in an
    intron of this transcript, in which case the frame genuinely is not known
    and is reported as unknown rather than assumed to be 0.
    """
    for chrom, strand, pos in ref_cds.get(d["gene"], []):
        if chrom != d["chrom"] or strand != d["strand"]:
            continue
        off = genomic_to_tx(d["exons"], pos, d["strand"])
        if off is not None:
            return off % 3
    return None


def gene_spans(tx):
    """-> {chrom: sorted [(start, end)]} merged over all reference transcripts.

    Strand is deliberately ignored. A transcript sitting antisense inside an
    annotated gene is not intergenic in any useful sense: its ORFs would be
    checked against the reference anyway, and calling it intergenic would
    invite the claim that it is a new locus when it is a new strand of an old
    one.
    """
    by = defaultdict(list)
    for d in tx.values():
        by[d["chrom"]].append((d["exons"][0][0], d["exons"][-1][1]))
    out = {}
    for c, iv in by.items():
        iv.sort()
        merged = [list(iv[0])]
        for s_, e_ in iv[1:]:
            if s_ <= merged[-1][1]:
                merged[-1][1] = max(merged[-1][1], e_)
            else:
                merged.append([s_, e_])
        out[c] = [tuple(x) for x in merged]
    return out


def exon_spans(tx):
    """-> {chrom: sorted [(start, end)]} merged over all reference EXONS.

    The reference the unannotated class is measured against. Against gene
    spans, a transcript inside an intron of an annotated gene is excluded.
    Against exons it is, because what it overlaps is annotated as transcribed
    but not as part of any mature transcript. For repeat and TE annotation
    that is the distinction that matters: an intronic TE copy and an
    intergenic one are both outside everything the reference says is exonic.
    """
    by = defaultdict(list)
    for d in tx.values():
        for s_, e_ in d["exons"]:
            by[d["chrom"]].append((s_, e_))
    out = {}
    for c, iv in by.items():
        iv.sort()
        merged = [list(iv[0])]
        for s_, e_ in iv[1:]:
            if s_ <= merged[-1][1]:
                merged[-1][1] = max(merged[-1][1], e_)
            else:
                merged.append([s_, e_])
        out[c] = [tuple(x) for x in merged]
    return out


def overlaps_gene(spans, chrom, start, end, pad=0):
    import bisect
    iv = spans.get(chrom)
    if not iv:
        return False
    i = bisect.bisect_right(iv, (end + pad, float("inf")))
    for s_, e_ in iv[max(0, i - 1):i + 1]:
        if s_ - pad <= end and start <= e_ + pad:
            return True
    return False


def call_orfs(prot, min_aa, require_atg):
    """Stop-bounded ORFs in one translated frame.

    -> [(protein_index_of_orf_start, orf_sequence)]
    """
    out, pos = [], 0
    for seg in prot.split("*"):
        if len(seg) >= min_aa:
            s_, rel = seg, 0
            if require_atg:
                m = seg.find("M")
                if m == -1 or len(seg) - m < min_aa:
                    s_ = ""
                else:
                    s_, rel = seg[m:], m
            if s_:
                out.append((pos + rel, s_))
        pos += len(seg) + 1       # +1 for the stop codon consumed by split
    return out


def flanks_of(prot, start, length, width=8):
    """The residues immediately before and after a peptide in its ORF.

    An empty string is the honest value at an ORF boundary: we do not know
    what precedes an ORF called from a stop codon, and inventing context there
    would feed the processing model a guess.
    """
    n = prot[max(0, start - width):start]
    c = prot[start + length:start + length + width]
    return n, c


NONCODING_DEFAULT = ("lincRNA,lncRNA,processed_transcript,antisense,"
                     "antisense_RNA,sense_intronic,sense_overlapping,"
                     "bidirectional_promoter_lncRNA,macro_lncRNA,"
                     "processed_pseudogene,unprocessed_pseudogene,"
                     "transcribed_unprocessed_pseudogene,"
                     "transcribed_processed_pseudogene,retained_intron,"
                     "TEC,misc_RNA")


def tile_orfs(d, seq, origin, lengths, min_aa, require_atg, flank_width,
              patient, alleles, transcript, orfs=None):
    """Every k-mer of every de novo ORF in a transcript. -> list of rows.

    Shared by the unannotated and non-coding classes, which differ only
    in how the transcript was selected, not in what is done to it. Neither has
    an annotated reading frame to inherit, so all frames are called from
    scratch and every k-mer is a candidate rather than only those crossing
    some feature.
    """
    rows = []
    strands = ("+", "-") if d["strand"] not in "+-" else (d["strand"],)
    for st in strands:
        tseq = seq if st == "+" else revcomp(seq)
        for frame in (0, 1, 2):
            prot_f = translate(tseq[frame:])
            for _orf_start, prot in call_orfs(prot_f, min_aa, require_atg):
                # One id per ORF, not per gene: a transcript can carry several
                # ORFs across strands and frames, and a signal-peptide call
                # belongs to the ORF the peptide actually came from.
                oid = f"{transcript}|{st}|f{frame}|{_orf_start}"
                if orfs is not None:
                    orfs[oid] = prot
                for L in lengths:
                    for start in range(0, len(prot) - L + 1):
                        pep = prot[start:start + L]
                        if set(pep) - AA:
                            continue
                        nf, cf = flanks_of(prot, start, L, flank_width)
                        rows.append({
                            "sample_id": patient, "peptide": pep,
                            "hla_allele": alleles, "gene": d["gene"],
                            "orf_id": oid,
                            "origin": origin, "transcript": transcript,
                            "chrom": d["chrom"], "junction": "",
                            "strand": st, "frame": frame,
                            "frame_support": "de_novo_orf",
                            "biotype": d.get("biotype", ""),
                            "n_flank": nf, "c_flank": cf,
                            "junction_offset_in_peptide": ""})
    return rows


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--gtf", required=True, help="your assembled/novel GTF")
    ap.add_argument("--reference-gtf", required=True,
                    help="the reference annotation to call novelty against, e.g. GENCODE")
    ap.add_argument("--genome", required=True, help="genome FASTA, .fa or .fa.gz")
    ap.add_argument("--junction-coords", default="intron1",
                    choices=["intron1", "bed", "exon"],
                    help="coordinate convention of --known-junctions. "
                         "intron1 (default) is STAR SJ.out.tab, regtools and "
                         "the GTEx junction tables: 1-based first and last "
                         "base of the intron. See read_junction_file. Get "
                         "this wrong and nothing is subtracted, silently, so "
                         "check the overlap figure the run prints.")
    ap.add_argument("--known-junctions",
                    help="junctions seen in normal tissue, to subtract "
                         "(chrom, start, end[, strand] per line)")
    ap.add_argument("--lengths", default="9",
                    help="peptide lengths, comma-separated (default 9; "
                         "8,9,10,11 is the full class-I range)")
    ap.add_argument("--require-atg", action="store_true",
                    help="only keep ORFs that start at a methionine upstream "
                         "of the junction")
    ap.add_argument("--reference-check", default="proteome",
                    choices=["none", "proteome", "sixframe"],
                    help="proteome: drop peptides found in the reference "
                         "proteome FASTA. sixframe: also drop anything found "
                         "in any of the six frames of --sixframe-fasta. "
                         "Default proteome.")
    ap.add_argument("--proteome", help="reference proteome FASTA for the check")
    ap.add_argument("--sixframe-fasta",
                    help="nucleotide FASTA to translate in six frames for the "
                         "strict check: the reference transcriptome, or the "
                         "genome itself if you have the time")
    ap.add_argument("--alleles", default="",
                    help="HLA alleles to write into the output, comma-separated")
    ap.add_argument("--expression",
                    help="optional TSV with gene_symbol and tpm, to carry "
                         "abundance into the ranking step. It also restricts "
                         "the junction and unannotated classes to the "
                         "identifiers it names; see "
                         "--no-restrict-to-expression.")
    ap.add_argument("--no-restrict-to-expression", action="store_true",
                    help="tile every transcript in the GTF, not only those "
                         "named in --expression. On a repeat or TE annotation "
                         "that is millions of ORFs and will exhaust memory "
                         "long before the scoring step.")
    ap.add_argument("--in-frame-only", action="store_true",
                    help="keep only junction peptides whose reading frame "
                         "agrees with the reference CDS of the same gene. "
                         "Drops frameshift-junction peptides, and drops "
                         "everything whose frame could not be determined, so "
                         "read the report before using it.")
    ap.add_argument("--noncoding", action="store_true",
                    help="also tile ORFs from annotated NON-CODING "
                         "transcripts: lincRNAs, antisense, retained introns, "
                         "pseudogenes and the rest. These are in the "
                         "reference annotation, so they are neither novel "
                         "junctions nor unannotated, but they have no "
                         "annotated protein, so nothing else in this pipeline "
                         "reaches them. Peptides from them are non-canonical "
                         "without the locus being novel.")
    ap.add_argument("--noncoding-source", default="reference",
                    choices=["reference", "mine"],
                    help="which GTF the non-coding transcripts come from: "
                         "the reference annotation (default) or your own "
                         "assembly")
    ap.add_argument("--noncoding-biotypes", default=NONCODING_DEFAULT,
                    help="comma-separated GTF biotypes to treat as "
                         "non-coding. Default covers the GENCODE and Ensembl "
                         "spellings of the usual classes.")
    ap.add_argument("--noncoding-genes",
                    help="restrict the non-coding class to these gene "
                         "symbols, one per line, or a TSV whose first column "
                         "is the symbol. Use your expression table: tiling "
                         "every lincRNA in GENCODE is tens of millions of "
                         "peptides, and the ones you have counts for are the "
                         "only ones you can rank anyway.")
    sf = ap.add_mutually_exclusive_group()
    sf.add_argument("--six-frame", dest="sixframe_mode", action="store_const",
                    const="all",
                    help="the six-frame search set is every annotated "
                         "transcript in --sixframe-fasta. A non-coding ORF "
                         "peptide is in a frame of its own source transcript "
                         "by construction, so for that class the search can "
                         "only say yes: the hit is recorded in "
                         "in_reference_sixframe and the row is kept. The "
                         "junction and unannotated classes are dropped on a "
                         "hit, which is the question they are asking.")
    sf.add_argument("--six-frame-coding", dest="sixframe_mode",
                    action="store_const", const="coding",
                    help="the narrower set: the CDS of the protein-coding "
                         "transcripts only. Pass a CDS FASTA (see "
                         "make_transcriptome.py --feature CDS); the "
                         "transcripts are restricted to the protein_coding "
                         "ones named in --reference-gtf, so an NMD isoform's "
                         "CDS is not in the set either. The source transcript "
                         "of a non-coding ORF is not in the set, so a hit is "
                         "evidence and every class is dropped on one.")
    ap.add_argument("--no-abundance-gene-fallback",
                    dest="abundance_gene_fallback", action="store_false",
                    help="do not give a tiled isoform with no row of its own "
                         "in --expression the abundance of its gene's "
                         "best-expressed isoform. Their tpm is then empty, "
                         "which the scorer turns into an abundance weight of "
                         "1, the maximum, so this is rarely what you want.")
    ap.add_argument("--dropped-out",
                    help="write every candidate the reference check discards "
                         "to this TSV, one row per candidate, with the reason "
                         "and the reference sequence that matched. Without it "
                         "a drop leaves nothing behind but a count in the "
                         "report, so a peptide that was tiled and then "
                         "filtered cannot be told from one that was never "
                         "tiled.")
    ap.add_argument("--drop-sixframe", action="store_true",
                    help="drop non-coding ORF peptides that occur in a "
                         "six-frame translation of the reference as well, "
                         "instead of recording them in the "
                         "in_reference_sixframe column. Off by default: an "
                         "ORF in an annotated non-coding transcript is in a "
                         "frame of a reference transcript by construction, "
                         "so this empties the class rather than filtering "
                         "it. The junction and unannotated classes are "
                         "dropped on a six-frame hit either way.")
    ap.add_argument("--no-junction", action="store_true",
                    help="drop the novel-junction class, keeping whichever "
                         "of the ORF classes were asked for.")
    ap.add_argument("--no-unannotated", "--no-intergenic",
                    dest="no_unannotated", action="store_true",
                    help="skip the unannotated path and report junctions "
                         "only")
    ap.add_argument("--min-orf-aa", type=int, default=20,
                    help="shortest de novo ORF to tile, in residues "
                         "(default 20). Only affects the unannotated and "
                         "non-coding classes, which call ORFs de novo.")
    ap.add_argument("--unannotated-vs", "--intergenic-vs", default="exon",
                    dest="unannotated_vs", choices=["gene", "exon"],
                    help="what a transcript must not overlap to belong to "
                         "the unannotated class. exon (default): no "
                         "reference exon, so intergenic loci, loci inside "
                         "introns and retained introns all qualify, which is "
                         "what 'transcribed from somewhere the annotation "
                         "does not call exonic' means. gene: the older, "
                         "narrower rule, no reference gene span at all, "
                         "which excludes everything intronic.")
    ap.add_argument("--unannotated-pad", "--intergenic-pad", type=int,
                    dest="unannotated_pad", default=0,
                    help="a transcript must be at least this far from the "
                         "reference feature it is measured against (default "
                         "0, so touching one is enough to exclude it). With "
                         "--unannotated-vs gene, raise it to keep "
                         "unannotated UTR extensions out of the class; "
                         "against exons a large pad would exclude most "
                         "intronic loci, which is the opposite of the "
                         "intent.")
    ap.add_argument("--flank-width", type=int, default=8,
                    help="residues of flanking context to record each side "
                         "(default 8, which is what MHCflurry's processing "
                         "predictor uses)")
    ap.add_argument("--sample-id", "--patient", dest="patient", default="",
                    help="label written to the sample_id column")
    ap.add_argument("--out", default="junction_candidates.tsv")
    ap.add_argument("--orf-fasta",
                    help="write the protein sequence of every de novo ORF "
                         "that produced a candidate, one record per ORF, "
                         "named by the orf_id column. This is what a "
                         "signal-peptide predictor needs: the novel, "
                         "unannotated and non-coding classes have no UniProt "
                         "entry to look the sequence up in.")
    ap.add_argument("--report", default="")
    a = ap.parse_args()
    # Checked here rather than where the search set is built, so that a run
    # missing it stops in a second instead of after an hour of tiling.
    if a.reference_check == "sixframe" and not a.sixframe_mode:
        ap.error("--reference-check sixframe needs --six-frame or "
                 "--six-frame-coding: the two search sets answer different "
                 "questions, and which one a run used has to be on the "
                 "command rather than inferred from the other flags. "
                 "--six-frame is every annotated transcript; "
                 "--six-frame-coding is the CDS of the protein-coding "
                 "transcripts, which is what the non-coding classes want.")
    lengths = sorted({int(x) for x in a.lengths.split(",")})
    log = lambda *m: print(*m, file=sys.stderr)

    log("reading your GTF …")
    mine = read_gtf_exons(a.gtf)
    log(f"  {len(mine):,} transcripts")
    log("reading the reference GTF …")
    ref = read_gtf_exons(a.reference_gtf)
    log(f"  {len(ref):,} transcripts")
    ref_cds = cds_starts_by_gene(a.reference_gtf)
    log(f"  {len(ref_cds):,} genes with an annotated CDS")
    ref_j = junction_set(ref)
    log(f"  {len(ref_j):,} reference junctions")

    known = (read_junction_file(a.known_junctions, a.junction_coords)
             if a.known_junctions else set())
    if a.known_junctions:
        log(f"  {len(known):,} known/normal junctions to subtract "
            f"(--junction-coords {a.junction_coords})")
        # A wrong coordinate convention subtracts nothing and says nothing,
        # so measure it: a normals panel and a reference annotation share
        # most of their junctions, and if they do not, the conventions
        # disagree rather than the biology.
        hit = len(known & ref_j)
        frac = hit / len(ref_j) if ref_j else 0.0
        log(f"  {hit:,} of {len(ref_j):,} reference junctions "
            f"({frac:.1%}) are also in that file")
        if frac < 0.20:
            log("  WARNING: that overlap is too low to be real. A normals "
                "panel should recover most annotated junctions. Almost "
                "certainly --junction-coords is wrong: try bed or exon, and "
                "do not trust the novel list until this figure is high.")
    else:
        log("  WARNING: no --known-junctions. Output is NOVEL vs the "
            "annotation, not TUMOUR-SPECIFIC.")

    novel = {}
    for t, d in mine.items():
        for (a1, b1) in introns_of(d):
            key = (d["chrom"], a1, b1, d["strand"])
            if key in ref_j or key in known:
                continue
            novel.setdefault(t, []).append((a1, b1))
    n_nov = sum(len(v) for v in novel.values())
    log(f"{n_nov:,} novel junctions in {len(novel):,} transcripts")

    intergenic = []
    if not a.no_unannotated:
        if a.unannotated_vs == "exon":
            spans = exon_spans(ref)
            against = "reference exon"
        else:
            spans = gene_spans(ref)
            against = "reference gene"
        for t, d in mine.items():
            lo, hi = d["exons"][0][0], d["exons"][-1][1]
            if not overlaps_gene(spans, d["chrom"], lo, hi, a.unannotated_pad):
                intergenic.append(t)
        log(f"{len(intergenic):,} transcripts overlap no {against} "
            f"within {a.unannotated_pad:,} bp and are treated as "
            f"unannotated")
        if a.unannotated_vs == "exon":
            log("  measured against exons, so a locus inside an intron "
                "counts as well as one between genes. Its peptides are still "
                "checked against the reference proteome and the six-frame "
                "translation, so an intronic locus that happens to encode "
                "annotated protein sequence is still dropped.")
        # a transcript cannot be both: an unannotated locus has no reference
        # junctions to be novel against, so its junctions are not informative
        # on their own and would double-count its peptides
        drop = set(intergenic) & set(novel)
        for t in drop:
            novel.pop(t)
        if drop:
            log(f"  {len(drop):,} of them also carry novel junctions and are "
                f"reported as unannotated only")

    # Before the restriction, not after: a --lincrna run asks for the
    # non-coding class alone, and leaving the junction class in play until
    # after this block made such a run die on a restriction that applies to
    # a class it was not producing.
    if a.no_junction:
        novel = {}

    # The abundance table is the list of loci this run is actually about.
    # Without this the junction and unannotated classes tile every locus in
    # the GTF and only attach abundance afterwards, which on a repeat or TE
    # annotation means millions of ORFs tiled to find a few hundred: the run
    # exhausts memory before it reaches the scoring step. Restricting here is
    # also what makes a group contrast mean anything, since the selected
    # transcripts are the ones the contrast picked.
    if a.expression and not a.no_restrict_to_expression and (novel or
                                                             intergenic):
        keys = expression_keys(a.expression)
        if not keys:
            log("  WARNING: no identifiers could be read from --expression, "
                "so the GTF classes are not restricted to it")
        else:
            def wanted(t_):
                return t_ in keys or mine[t_]["gene"] in keys
            n_j, n_i = len(novel), len(intergenic)
            novel = {t_: v for t_, v in novel.items() if wanted(t_)}
            intergenic = [t_ for t_ in intergenic if wanted(t_)]
            log(f"restricted to the {len(keys):,} identifiers in "
                f"--expression: {len(novel):,} of {n_j:,} junction "
                f"transcripts and {len(intergenic):,} of {n_i:,} unannotated "
                f"transcripts remain")
            if ((n_j or n_i) and not novel and not intergenic
                    and not a.noncoding):
                sys.exit(
                    "the abundance table and the GTF share no identifiers, so "
                    "restricting to it left nothing to tile. The table is "
                    f"keyed on values like {sorted(keys)[:3]} and the GTF's "
                    f"transcripts are named like "
                    f"{sorted(list(mine))[:3]}. Fix the key column, or pass "
                    "--no-restrict-to-expression to tile the whole GTF, which "
                    "on a repeat annotation needs far more memory.")

    noncoding = []
    if a.noncoding:
        want = {b.strip().lower() for b in a.noncoding_biotypes.split(",")
                if b.strip()}
        pool = ref if a.noncoding_source == "reference" else mine
        keep_genes = None
        if a.noncoding_genes:
            keep_genes = set()
            with opener(a.noncoding_genes) as fh:
                for line in fh:
                    g = re.split(r"[\t ,]+", line.strip())[0] if line.strip() else ""
                    if g and not g.startswith("#"):
                        keep_genes.add(g)
            keep_genes.discard("gene_symbol")
            keep_genes.discard("gene")
            log(f"  restricting non-coding transcripts to "
                f"{len(keep_genes):,} gene symbols")
        typed = sum(1 for d in pool.values() if d.get("biotype"))
        if not typed:
            log("  WARNING: that GTF carries no gene_type/biotype attribute, "
                "so no transcript can be selected as non-coding. Use a "
                "GENCODE or Ensembl annotation, or pass --noncoding-genes "
                "and --noncoding-biotypes to match what it does carry.")
        for t, d in pool.items():
            if d.get("biotype", "").lower() not in want:
                continue
            if keep_genes is not None and d["gene"] not in keep_genes:
                continue
            noncoding.append((t, d))
        log(f"{len(noncoding):,} annotated non-coding transcripts selected "
            f"from the {a.noncoding_source} GTF")
        if len(noncoding) > 5000 and not a.noncoding_genes:
            log("  WARNING: that is a lot of transcripts and will produce "
                "millions of peptides. Pass --noncoding-genes with the genes "
                "you actually have counts for.")

    if not novel and not intergenic and not noncoding:
        sys.exit("no novel junctions, unannotated transcripts or non-coding "
                 "transcripts — nothing to do")

    n_tile = len(novel) + len(intergenic) + len(noncoding)
    if n_tile > 50000:
        log(f"  WARNING: {n_tile:,} transcripts will be tiled. ORFs are held "
            f"in memory until the reference check, so this needs roughly "
            f"{max(4, n_tile // 2000)} GB and may be killed on a smaller "
            f"allocation. If most of these are repeat loci, restrict the "
            f"abundance table to the loci you are actually asking about.")

    chroms = ({mine[t]["chrom"] for t in novel}
              | {mine[t]["chrom"] for t in intergenic}
              | {d["chrom"] for _t, d in noncoding})
    log(f"loading {len(chroms)} sequence(s) from the genome …")
    g = load_genome(a.genome, chroms)
    missing = chroms - set(g)
    if missing:
        log(f"  WARNING: not in the genome FASTA: {sorted(missing)[:5]}")

    rows = []
    for t, js in sorted(() if a.no_junction else novel.items()):
        d = mine[t]
        chrom = d["chrom"]
        if chrom not in g:
            continue
        seq = "".join(g[chrom][s - 1:e] for s, e in d["exons"])
        # transcript-coordinate offset of each exon start
        offs, acc = [], 0
        for s, e in d["exons"]:
            offs.append(acc)
            acc += e - s + 1
        ref_frame = frame_from_reference(d, ref_cds)
        for (donor_end, acceptor_start) in js:
            # the junction sits after the exon whose end == donor_end
            k = next((i for i, (s, e) in enumerate(d["exons"]) if e == donor_end), None)
            if k is None:
                continue
            cut = offs[k] + (d["exons"][k][1] - d["exons"][k][0] + 1)  # nt after donor
            tseq = seq
            jpos = cut
            if d["strand"] == "-":
                tseq = revcomp(seq)
                jpos = len(seq) - cut
            frames = [(f, translate(tseq[f:])) for f in (0, 1, 2)]
            for frame, prot, rel, hybrid in orfs_covering(frames, jpos, lengths):
                support = ("unknown" if ref_frame is None else
                           "reference_cds" if frame == ref_frame
                           else "alt_frame")
                if a.in_frame_only and support != "reference_cds":
                    continue
                if a.require_atg:
                    m = prot.rfind("M", 0, rel + 1)
                    if m == -1:
                        continue
                    prot, rel = prot[m:], rel - m
                for L in lengths:
                    for start in range(max(0, rel - L + 1), min(rel + 1, len(prot) - L + 1)):
                        pep = prot[start:start + L]
                        if len(pep) != L or set(pep) - AA:
                            continue
                        # must straddle the junction, which is a different
                        # test depending on whether the junction falls inside
                        # a codon or between two. See orfs_covering.
                        if hybrid:
                            spans = start <= rel < start + L
                        else:
                            spans = (start <= rel - 1) and (rel < start + L)
                        if not spans:
                            continue
                        nf, cf = flanks_of(prot, start, L, a.flank_width)
                        rows.append({"sample_id": a.patient, "peptide": pep,
                                     "hla_allele": a.alleles, "gene": d["gene"],
                                     "origin": "novel_junction",
                                     "transcript": t, "chrom": chrom,
                                     "junction": f"{donor_end}-{acceptor_start}",
                                     "strand": d["strand"], "frame": frame,
                                     "frame_support": support,
                                     "n_flank": nf, "c_flank": cf,
                                     "junction_offset_in_peptide": rel - start})
    def splice(d):
        return "".join(g[d["chrom"]][s_ - 1:e_] for s_, e_ in d["exons"])

    orf_seqs = {}
    for t in sorted(intergenic):
        d = mine[t]
        if d["chrom"] not in g:
            continue
        rows += tile_orfs(d, splice(d), "unannotated", lengths,
                          a.min_orf_aa, a.require_atg, a.flank_width,
                          a.patient, a.alleles, t, orf_seqs)

    for t, d in sorted(noncoding):
        if d["chrom"] not in g:
            continue
        rows += tile_orfs(d, splice(d), "noncoding_orf", lengths,
                          a.min_orf_aa, a.require_atg, a.flank_width,
                          a.patient, a.alleles, t, orf_seqs)

    log(f"{len(rows):,} peptides from all classes before the reference check")

    # dedupe on peptide + junction
    seen, uniq = set(), []
    for r in rows:
        k = (r["peptide"], r["origin"], r["junction"], r["chrom"])
        if k not in seen:
            seen.add(k)
            uniq.append(r)
    rows = uniq
    log(f"{len(rows):,} unique peptides before the reference check")
    if not rows:
        sys.exit("no novel peptides were produced")

    # ---- reference check -------------------------------------------------
    dropped = {}
    if a.reference_check != "none":
        if not a.proteome:
            sys.exit("--reference-check needs --proteome")
        peps = sorted({r["peptide"] for r in rows})
        log(f"reference check against the proteome ({len(peps):,} peptides) …")
        prot_src = grep_hits(peps, a.proteome, protein=True, with_sources=True)
        hits = set(prot_src)
        log(f"  {len(hits):,} found in the reference proteome")
        sixframe, sf_src = set(), {}
        if a.reference_check == "sixframe":
            if not a.sixframe_fasta:
                sys.exit("--reference-check sixframe needs --sixframe-fasta")
            remaining = [p for p in peps if p not in hits]
            log(f"six-frame check of {a.sixframe_fasta} "
                f"({len(remaining):,} peptides still standing) …")
            # coding mode restricts the set to the protein_coding transcripts
            # the reference GTF names, so that an NMD isoform's CDS -- GENCODE
            # gives those a CDS too -- is not in it. The FASTA itself should be
            # coding sequence: make_transcriptome.py --feature CDS.
            keep_ids, keep_bt, n_tx = set(), [], 0
            if a.sixframe_mode == "coding":
                keep_bt = ["protein_coding"]
                for t, d in read_gtf_exons(a.reference_gtf,
                                           feature="CDS").items():
                    if (d.get("biotype") or "").lower() == "protein_coding":
                        n_tx += 1
                        keep_ids.add(t)
                        keep_ids.add(t.split(".")[0])
                log(f"  --six-frame-coding: the search set is the CDS of the "
                    f"{n_tx:,} protein-coding transcripts in "
                    f"{os.path.basename(a.reference_gtf)}")
                if not keep_ids:
                    log(f"  WARNING: {a.reference_gtf} names no protein_coding "
                        f"transcript with a CDS, so the restriction falls back "
                        f"to the FASTA's own header fields and may not act at "
                        f"all")
            else:
                log("  --six-frame: the search set is every annotated "
                    "transcript in the FASTA")
            sf_src = sixframe_hits(remaining, a.sixframe_fasta,
                                   keep_ids=keep_ids, keep_biotypes=keep_bt,
                                   with_sources=True)
            sixframe = set(sf_src)
            log(f"  {len(sixframe):,} more found in a six-frame translation")
        # A six-frame hit means different things to different classes, so it
        # is not one rule.
        #
        # novel_junction and unannotated come from sequence the
        # annotation does not have. A peptide of theirs turning up in some
        # frame of a reference transcript means the novelty was an artefact,
        # so it is dropped.
        #
        # noncoding_orf comes from a transcript that IS in the reference, so
        # its peptides are in a frame of a reference transcript by
        # construction, every one of them. Dropping those empties the class
        # instead of filtering it. The frame is unannotated, which is the
        # whole question the class asks, and the six-frame search cannot
        # answer it. So the hit is recorded in in_reference_sixframe and the
        # row is kept. Pass --drop-sixframe for the old behaviour.
        #
        # Under --six-frame-coding the source transcript is not in the set at
        # all, so the hit is no longer a tautology and the row is dropped like
        # any other. Worth knowing what such a hit is and is not: the proteome
        # check has already run over the same peptides, and the translated
        # frame of a CDS is the protein, so a peptide still standing here can
        # only have matched one of the other five frames of a CDS. That is
        # evidence the sequence exists in the reference, not evidence that
        # anything translates it.
        restricted = a.sixframe_mode == "coding"
        drop_sixframe_for = {"novel_junction", "unannotated"}
        if restricted:
            drop_sixframe_for.add("noncoding_orf")
        for r in rows:
            r["in_reference_sixframe"] = ("yes" if r["peptide"] in sixframe
                                          else "")
        def is_dropped(r):
            if r["peptide"] in hits:
                return ("in the reference proteome",
                        prot_src.get(r["peptide"], ""))
            if r["peptide"] in sixframe and (
                    a.drop_sixframe or r["origin"] in drop_sixframe_for):
                return ("in a six-frame translation of the reference",
                        sf_src.get(r["peptide"], ""))
            return ("", "")
        drop_rows, kept = [], []
        for r in rows:
            why, src = is_dropped(r)
            if not why:
                kept.append(r)
                continue
            dropped[r["peptide"]] = why
            d = dict(r)
            d["drop_reason"] = why
            d["drop_matched"] = src
            drop_rows.append(d)
        if a.dropped_out:
            write_dropped(a.dropped_out, drop_rows)
            log(f"wrote {a.dropped_out} ({len(drop_rows):,} dropped "
                f"candidates, with the reason and the sequence that matched)")
            by = {}
            for d in drop_rows:
                by[(d["origin"], d["drop_reason"])] = by.get(
                    (d["origin"], d["drop_reason"]), 0) + 1
            for (o, w), n in sorted(by.items()):
                log(f"  {o or '(unlabelled)'}: {n:,} {w}")
        elif drop_rows:
            log(f"  NOTE: {len(drop_rows):,} candidates were dropped by the "
                f"reference check and no record of them is being written. "
                f"Pass --dropped-out to get one; without it a candidate that "
                f"was tiled and then filtered looks exactly like one that was "
                f"never tiled.")
        n_recorded = sum(1 for r in kept if r["in_reference_sixframe"])
        if n_recorded:
            why_kept = ("the frame they were found in is one nothing "
                        "translates, the translated frames being the "
                        "reference proteome, which was checked first"
                        if restricted else
                        "their class lives in reference transcripts by "
                        "construction")
            log(f"  {n_recorded:,} kept with in_reference_sixframe=yes: "
                f"{why_kept}, so a six-frame hit is not evidence against "
                f"them")
        rows = kept
    log(f"{len(rows):,} peptides survive as genuinely novel")

    tpm = read_abundance(a.expression) if a.expression else {}
    # The non-coding class admits a transcript because its GENE is in the
    # abundance table and then tiles every isoform of that gene, but a
    # transcript-level table names only the isoforms it quantified. Joining on
    # the transcript alone therefore leaves the siblings with no abundance at
    # all -- 97,092 of 296,349 candidates in one liver patient -- and an empty
    # tpm is not neutral downstream: the scorer turns it into a weight of 1,
    # the maximum. So an isoform with no row of its own falls back to the
    # highest value its gene has in the table, which is the number that
    # justified tiling the gene in the first place. tpm_source says which of
    # the three joins a row got, because a fallback is not a measurement of
    # that isoform.
    gene_best = {}
    if tpm:
        tx2gene = {}
        for pool in (ref, mine):
            for t_, d_ in pool.items():
                g_ = d_.get("gene")
                if g_:
                    tx2gene[t_] = g_
                    tx2gene[t_.split(".")[0]] = g_
        for k, v in tpm.items():
            g_ = tx2gene.get(k) or tx2gene.get(k.split(".")[0])
            if g_ and g_ not in tpm:
                gene_best[g_] = max(v, gene_best.get(g_, 0.0))
    fields = ["sample_id", "peptide", "hla_allele", "gene", "tpm",
              "tpm_source", "origin",
              "transcript", "chrom", "junction", "strand", "frame",
              "frame_support", "biotype", "n_flank", "c_flank",
              "junction_offset_in_peptide", "orf_id",
              "in_reference_sixframe"]
    with open(a.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, delimiter="\t", fieldnames=fields,
                           extrasaction="ignore", lineterminator="\n")
        w.writeheader()
        joined, by_src = 0, {}
        for r in rows:
            # Transcript first, then gene. A TE or de novo table is keyed by
            # transcript id, and several transcripts of one gene can carry
            # different abundances; joining on the gene would give them all
            # the same number.
            t_ = r.get("transcript", "")
            g_ = r.get("gene", "")
            if t_ in tpm:
                r["tpm"], r["tpm_source"] = tpm[t_], "transcript"
            elif t_.split(".")[0] in tpm:
                r["tpm"] = tpm[t_.split(".")[0]]
                r["tpm_source"] = "transcript"
            elif g_ in tpm:
                r["tpm"], r["tpm_source"] = tpm[g_], "gene"
            elif a.abundance_gene_fallback and g_ in gene_best:
                r["tpm"], r["tpm_source"] = gene_best[g_], "sibling_isoform"
            else:
                r["tpm"], r["tpm_source"] = "", ""
            if r["tpm"] != "":
                joined += 1
                by_src[r["tpm_source"]] = by_src.get(r["tpm_source"], 0) + 1
            w.writerow(r)
        if by_src.get("sibling_isoform"):
            log(f"  {by_src['sibling_isoform']:,} candidates took their "
                f"abundance from the highest-expressed isoform of their own "
                f"gene, their own transcript having no row in the table; "
                f"tpm_source says sibling_isoform. "
                f"--no-abundance-gene-fallback leaves them empty instead, "
                f"which the scorer reads as the maximum weight.")
    log(f"wrote {a.out} ({len(rows):,} rows)")
    if a.expression and rows:
        if not tpm:
            log(f"  WARNING: no usable rows were read from --expression "
                f"({a.expression}), so every candidate is written with no "
                f"abundance and the ranking will be binding-only. The "
                f"abundance term is NOT dropped downstream: it becomes 1 for "
                f"every peptide, the maximum.")
        elif not joined:
            log(f"  WARNING: --expression names {len(tpm):,} identifier(s) "
                f"but none of them matched any candidate's transcript or "
                f"gene, so every candidate is written with no abundance and "
                f"the ranking will be binding-only. Identifiers in the table "
                f"look like: {', '.join(sorted(tpm)[:3])}; candidates carry "
                f"transcripts like {rows[0].get('transcript', '')!r} and "
                f"genes like {rows[0].get('gene', '')!r}. A transcript "
                f"version suffix on one side only is the usual cause.")
        elif joined < len(rows):
            log(f"  {len(rows) - joined:,} of {len(rows):,} candidates got no "
                f"abundance from --expression; their tpm column is empty")
    if a.orf_fasta:
        kept = {r.get("orf_id") for r in rows if r.get("orf_id")}
        with open(a.orf_fasta, "w") as fh:
            for oid in sorted(kept):
                seq = orf_seqs.get(oid)
                if not seq:
                    continue
                fh.write(f">{oid}\n")
                for i in range(0, len(seq), 60):
                    fh.write(seq[i:i + 60] + "\n")
        log(f"wrote {a.orf_fasta} ({len(kept):,} ORFs)")
    if a.report:
        with open(a.report, "w") as fh:
            fh.write(f"your GTF: {a.gtf}\nreference GTF: {a.reference_gtf}\n")
            fh.write(f"reference junctions: {len(ref_j):,}\n")
            fh.write(f"known/normal junctions subtracted: {len(known):,}\n")
            fh.write(f"novel junctions: {n_nov:,} in {len(novel):,} transcripts\n")
            fh.write(f"unannotated transcripts: {len(intergenic):,} "
                     f"(vs {a.unannotated_vs}s, pad "
                     f"{a.unannotated_pad:,} bp, min ORF "
                     f"{a.min_orf_aa} aa)\n")
            for k in ("reference_cds", "alt_frame", "unknown"):
                fh.write(f"junction peptides in frame {k}: "
                         f"{sum(1 for r in rows if r.get('frame_support') == k):,}\n")
            fh.write(f"non-coding transcripts: {len(noncoding):,} "
                     f"(source {a.noncoding_source})\n")
            for cls in ("novel_junction", "unannotated", "noncoding_orf"):
                fh.write(f"surviving {cls}: "
                         f"{sum(1 for r in rows if r['origin'] == cls):,}\n")
            fh.write(f"peptides before reference check: {len(seen):,}\n")
            fh.write(f"dropped as present in the reference: {len(dropped):,}\n")
            fh.write(f"surviving: {len(rows):,}\n")
            fh.write(f"reference check: {a.reference_check}\n")
            sf_from = ("the CDS of the protein-coding transcripts "
                       "(--six-frame-coding)" if a.sixframe_mode == "coding"
                       else "every annotated transcript in the FASTA "
                            "(--six-frame)")
            fh.write(f"six-frame search set: {sf_from}\n")
            fh.write(f"dropped-candidate ledger: "
                     f"{a.dropped_out or '(not written)'}\n")
            fh.write(f"kept with in_reference_sixframe=yes: "
                     f"{sum(1 for r in rows if r.get('in_reference_sixframe')):,}"
                     f"\n")
        log(f"wrote {a.report}")
    if not a.alleles:
        log("NOTE: no --alleles given, so the hla_allele column is empty. "
            "rank_candidates.py needs it; fill it in before ranking.")
    return 0


DROPPED_FIELDS = ("sample_id", "peptide", "hla_allele", "gene", "origin",
                  "transcript", "chrom", "junction", "strand", "frame",
                  "frame_support", "biotype", "orf_id", "drop_reason",
                  "drop_matched")


def write_dropped(path, rows):
    """The ledger of candidates the reference check discarded.

    One row per dropped candidate, not per peptide: the same peptide can be
    tiled from several transcripts and a reviewer asking why a validated
    ligand is missing needs to see each of them. drop_matched names the
    reference sequence the peptide was found in, so "tiled then filtered" can
    be told from "never tiled" and the filter's own verdict can be checked.
    """
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, delimiter="\t", fieldnames=list(DROPPED_FIELDS),
                           extrasaction="ignore", lineterminator="\n")
        w.writeheader()
        for r in rows:
            w.writerow(r)


def grep_hits(peps, fasta, protein=True, with_sources=False):
    """Fixed-string search for each peptide in a FASTA, sequence lines joined.

    with_sources returns {peptide: header of a record it was found in} instead
    of a set. Any one matching record is reported, not all of them.
    """
    with tempfile.TemporaryDirectory() as td:
        flat = os.path.join(td, "flat.txt")
        src = []
        with open(flat, "w") as out, opener(fasta) as fh:
            buf, header = [], ""
            for line in fh:
                if line[0] == ">":
                    if buf:
                        out.write("".join(buf).upper() + "\n")
                        src.append(header)
                    buf, header = [], line[1:].strip()
                else:
                    buf.append(line.strip())
            if buf:
                out.write("".join(buf).upper() + "\n")
                src.append(header)
        return _grep(peps, flat, td, src if with_sources else None)


# The column names run_pipeline.read_tpm accepts, kept in step with it. This
# file used to look for a column called exactly "gene_symbol", which is what
# select_abundance.py writes; a table headed transcript_id, which is what a
# published supplementary table ships and what --tpm documents as acceptable,
# was read by run_pipeline and then silently ignored here, so every candidate
# went out with no abundance and the scorer gave them all the maximum weight.
ABUNDANCE_KEY_COLS = ("gene_symbol", "gene", "gene_name", "symbol", "gene_id",
                      "transcript_id", "transcript", "target_id", "name", "id")
ABUNDANCE_VALUE_COLS = ("tpm", "fpkm", "cpm", "expression", "abundance",
                        "rpkm")


def read_abundance(path):
    """Abundance table -> {identifier: value}, keeping the max per identifier.

    Accepts tab- or comma-separated input and any of the key and value column
    names run_pipeline.read_tpm accepts, so that the two readers of the same
    --tpm file agree about what it is called.
    """
    out = {}
    with opener(path) as fh:
        head = fh.readline()
    delim = "\t" if "\t" in head else ("," if "," in head else "\t")
    with opener(path) as fh:
        rdr = csv.DictReader(fh, delimiter=delim)
        low = {k.strip().lower(): k for k in (rdr.fieldnames or [])}
        gcol = next((low[k] for k in ABUNDANCE_KEY_COLS if k in low), None)
        vcol = next((low[k] for k in ABUNDANCE_VALUE_COLS if k in low), None)
        if not gcol or not vcol:
            log(f"  WARNING: {path}: no recognised identifier and abundance "
                f"column pair. Saw: {rdr.fieldnames}. Expected one of "
                f"{', '.join(ABUNDANCE_KEY_COLS)} and one of "
                f"{', '.join(ABUNDANCE_VALUE_COLS)}.")
            return out
        for r in rdr:
            try:
                v = float((r.get(vcol) or "").strip())
            except (TypeError, ValueError):
                continue
            g = (r.get(gcol) or "").strip()
            if g:
                out[g] = max(v, out.get(g, 0.0))
    return out


def expression_keys(path):
    """Every identifier named in an abundance table. -> set of str

    The table's key column is written by select_abundance.py as
    gene_symbol, but for a TE or repeat matrix the value in it is a
    transcript id, not a gene symbol. Both are returned, so a caller can
    match a GTF transcript id or its gene against the same set.
    """
    keys = set()
    try:
        with opener(path) as fh:
            rdr = csv.DictReader(fh, delimiter="\t")
            cands = [c for c in (rdr.fieldnames or [])
                     if c and c.strip().lower() in
                     ("gene_symbol", "gene", "gene_name", "gene_id",
                      "symbol", "transcript", "transcript_id", "feature",
                      "name", "id")]
            for r in rdr:
                for c in cands:
                    v = (r.get(c) or "").strip()
                    if v:
                        keys.add(v)
    except OSError:
        return set()
    keys.discard("gene_symbol")
    keys.discard("gene")
    return keys


def _grep(peps, search_file, td, line_src=None):
    """Which of `peps` occur anywhere in the search set. -> set

    line_src, when given, is one label per line of search_file; the return is
    then {peptide: label of a line it was found on} instead of a set.

    `grep -o` reports NON-overlapping matches: having matched one needle it
    resumes scanning after it, so a second needle overlapping the first is
    never reported. Candidate peptides are tiled k-mers and therefore overlap
    heavily, so a single pass silently under-reports the hits, and a peptide
    that is in the reference survives as "novel". Passing again with the
    needles already found removed lets the ones they were hiding match, and
    repeating to a fixpoint is exact: if a pass over the remaining needles
    finds nothing, none of them occurs, because grep would have reported at
    least one match if any did.
    """
    if not peps:
        return {} if line_src is not None else set()
    pat = os.path.join(td, "pat.txt")
    hits = {}

    def label(lineno):
        if line_src is None:
            return ""
        i = lineno - 1
        return line_src[i] if 0 <= i < len(line_src) else ""

    if shutil.which("grep"):
        remaining = list(peps)
        want = set(remaining)
        while remaining:
            with open(pat, "w") as fh:
                fh.write("\n".join(remaining) + "\n")
            cmd = ["grep", "-o", "-F", "-f", pat, search_file]
            if line_src is not None:
                cmd.insert(1, "-n")
            r = subprocess.run(cmd, capture_output=True, text=True)
            found = set()
            for line in r.stdout.split("\n"):
                if not line:
                    continue
                if line_src is None:
                    p, n = line, 0
                else:
                    num, _, p = line.partition(":")
                    try:
                        n = int(num)
                    except ValueError:
                        continue
                if p in want and p not in hits:
                    hits[p] = label(n)
                    found.add(p)
            if not found:
                break
            remaining = [p for p in remaining if p not in hits]
    else:
        for n, line in enumerate(open(search_file), 1):
            for p in peps:
                if p not in hits and p in line:
                    hits[p] = label(n)
    return hits if line_src is not None else set(hits)


def sixframe_hits(peps, nt_fasta, skip_ids=(), skip_biotypes=(),
                  keep_ids=(), keep_biotypes=(), with_sources=False):
    """Translate a nucleotide FASTA in all six frames and search it.

    skip_ids      transcript ids to leave out of the search, matched on the
                  first whitespace- or pipe-separated token of the header,
                  with and without an Ensembl version suffix.
    skip_biotypes biotypes to leave out, matched against the pipe-separated
                  fields of a GENCODE-style header. Covers a transcript FASTA
                  downloaded from GENCODE, where the ids alone would not tell
                  you the biotype.
    keep_ids      the inverse: when given, ONLY these transcript ids are in
                  the search set.
    keep_biotypes the inverse of skip_biotypes, matched the same way. A record
                  is kept if its id is in keep_ids or its header carries one
                  of these biotypes.
    with_sources  return {peptide: "transcript_id frame"} instead of a set.

    Restricting the search set is how the check stays meaningful for a class
    whose own source transcripts are in the reference: a lincRNA ORF peptide
    is in a frame of its own lincRNA transcript by construction, so with those
    transcripts in the search set the search can only ever say yes. Leaving
    them out is the blunt version; building the set from protein_coding
    transcripts alone is the sharp one, because the question the check is
    there to ask is whether the peptide is already made from a transcript that
    is actually translated, and a pseudogene or a retained intron answers that
    question no better than the lincRNA itself does.
    """
    if not peps:
        return {} if with_sources else set()
    skip_ids = set(skip_ids)
    skip_biotypes = {b.lower() for b in skip_biotypes if b}
    keep_ids = set(keep_ids)
    keep_biotypes = {b.lower() for b in keep_biotypes if b}
    restricting = bool(keep_ids or keep_biotypes)

    def tx_id(header):
        fields = header.split("|")
        return fields[0].split()[0] if fields[0].split() else ""

    def skipped(header):
        fields = header.split("|")
        first = tx_id(header)
        if restricting:
            if first in keep_ids or first.split(".")[0] in keep_ids:
                return False
            if any(f.strip().lower() in keep_biotypes for f in fields[1:]):
                return False
            return True
        if first in skip_ids or first.split(".")[0] in skip_ids:
            return True
        return any(f.strip().lower() in skip_biotypes for f in fields[1:])

    with tempfile.TemporaryDirectory() as td:
        flat = os.path.join(td, "sixframe.txt")
        n, left_out = 0, 0
        src = [] if with_sources else None
        with open(flat, "w") as out, opener(nt_fasta) as fh:
            buf, header = [], ""

            def emit(seq, header):
                nonlocal n, left_out
                if not seq:
                    return
                if (skip_ids or skip_biotypes or restricting) and skipped(header):
                    left_out += 1
                    return
                n += 1
                for strand, s in (("+", seq), ("-", revcomp(seq))):
                    for f in (0, 1, 2):
                        out.write(translate(s[f:]) + "\n")
                        if src is not None:
                            src.append(f"{tx_id(header)} frame {strand}{f + 1}")
            for line in fh:
                if line[0] == ">":
                    emit("".join(buf).upper(), header)
                    header, buf = line[1:].strip(), []
                else:
                    buf.append(line.strip())
            emit("".join(buf).upper(), header)
        print(f"  translated {n:,} sequences in six frames", file=sys.stderr)
        if restricting:
            if not n:
                print(f"  WARNING: the six-frame search set was restricted by "
                      f"biotype and nothing matched, so the search set is "
                      f"EMPTY and the check can only say no. Either this "
                      f"FASTA's headers carry ids the reference GTF does not "
                      f"know, or the biotype names do not match the "
                      f"annotation's spelling.", file=sys.stderr)
            else:
                print(f"  left {left_out:,} transcripts out: the search set "
                      f"is the {n:,} records of the biotypes asked for, so a "
                      f"hit means the peptide is in a frame of one of those",
                      file=sys.stderr)
        elif left_out:
            print(f"  left {left_out:,} transcripts out of the search: "
                  f"their biotype is one the non-coding class comes from, so "
                  f"a hit in them would say nothing", file=sys.stderr)
        elif skip_ids or skip_biotypes:
            print(f"  WARNING: asked to leave non-coding transcripts out of "
                  f"the six-frame search, but none of the "
                  f"{n:,} records matched. Either this FASTA has none, or "
                  f"its headers do not carry ids the reference GTF knows. "
                  f"The check is then still self-fulfilling for the "
                  f"non-coding class.", file=sys.stderr)
        return _grep(peps, flat, td, src)


if __name__ == "__main__":
    raise SystemExit(main())
