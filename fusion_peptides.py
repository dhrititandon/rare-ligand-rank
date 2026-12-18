#!/usr/bin/env python3
"""Peptides spanning a gene fusion, from a fusion caller's output.

    python fusion_peptides.py \
        --fusions       arriba/fusions.tsv \
        --proteome      UP000005640_9606.fasta.gz \
        --sixframe-fasta reference_transcripts.fa.gz \
        --alleles       "HLA-A*02:01" \
        --out           candidates_fusion.tsv

Why this is a separate input and not read off the GTF: a GTF line carries one
chromosome, so an interchromosomal fusion cannot be written in a GTF at all.
A readthrough between two neighbouring genes can be, and the novel-junction
class already catches that one. Everything else needs a caller that reports
breakpoints, and the two in common use both already hand over the fused
protein, which is the only thing this class needs.

Formats read, decided from the header:

  Arriba       fusions.tsv. Uses `peptide_sequence`, where `|` marks the
               breakpoint and lower case marks residues translated after a
               frameshift. `reading_frame` says in-frame, out-of-frame or
               stop-codon.
  STAR-Fusion  the coding-effect table. Uses `FUSION_TRANSL` for the protein
               and `CDS_LEFT_RANGE` for how much of it came from the 5'
               partner, with `PROT_FUSION_TYPE` for the frame.

What comes out: every k-mer that touches the join. For an in-frame fusion
that is the handful of windows straddling the breakpoint, because everything
either side is ordinary self protein. For a frameshift fusion it is every
window from the breakpoint to the new stop, because all of that is novel
sequence. Then the same novelty check as the other classes: anything already
present in the reference proteome or in a six-frame translation of the
reference transcripts is dropped.
"""
from __future__ import annotations

import argparse
import csv
import os
import sys
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

from novel_peptides import (AA, grep_hits, opener, sixframe_hits)  # noqa: E402


def log(*m):
    print(*m, file=sys.stderr)


def _rows(path):
    with opener(path) as fh:
        head = fh.readline().rstrip("\n")
        if not head:
            sys.exit(f"{path}: empty file")
        cols = [c.strip().lstrip("#") for c in head.split("\t")]
        for line in fh:
            line = line.rstrip("\n")
            if not line or line.startswith("#"):
                continue
            f = line.split("\t")
            yield cols, dict(zip(cols, f))


def parse_arriba(path):
    """-> [(name, protein, breakpoint_aa, frame, coords)]"""
    out, counts = [], defaultdict(int)
    for cols, r in _rows(path):
        pep = (r.get("peptide_sequence") or "").strip()
        if not pep or pep == ".":
            counts["no peptide_sequence (caller could not translate it)"] += 1
            continue
        if "|" not in pep:
            counts["peptide_sequence has no breakpoint marker"] += 1
            continue
        left, right = pep.split("|", 1)
        prot = (left + right).replace("?", "")
        bp = len(left.replace("?", ""))
        frame = (r.get("reading_frame") or "").strip() or "unknown"
        # Arriba lower-cases residues translated after a frameshift.
        shifted = any(c.islower() for c in right)
        kind = "frameshift_fusion" if (shifted or frame == "out-of-frame") \
            else "inframe_fusion"
        name = f"{r.get('gene1', '?')}--{r.get('gene2', '?')}"
        coords = f"{r.get('breakpoint1', '')}|{r.get('breakpoint2', '')}"
        out.append((name, prot.upper(), bp, kind, coords,
                    (r.get("confidence") or "").strip()))
    return out, counts


def parse_starfusion(path):
    out, counts = [], defaultdict(int)
    for cols, r in _rows(path):
        prot = (r.get("FUSION_TRANSL") or "").strip()
        if not prot or prot == ".":
            counts["no FUSION_TRANSL (not a coding-effect table, or "
                   "untranslatable)"] += 1
            continue
        rng = (r.get("CDS_LEFT_RANGE") or "").strip()
        bp = None
        if "-" in rng:
            try:
                bp = int(rng.split("-")[1]) // 3
            except ValueError:
                bp = None
        if bp is None:
            counts["no CDS_LEFT_RANGE, so the breakpoint cannot be placed"] += 1
            continue
        kind = ("frameshift_fusion"
                if "FRAMESHIFT" in (r.get("PROT_FUSION_TYPE") or "").upper()
                else "inframe_fusion")
        name = (r.get("FusionName") or
                f"{r.get('LeftGene', '?')}--{r.get('RightGene', '?')}")
        coords = f"{r.get('LeftBreakpoint', '')}|{r.get('RightBreakpoint', '')}"
        out.append((name, prot.upper(), bp, kind, coords, ""))
    return out, counts


def read_fusions(path, fmt="auto"):
    with opener(path) as fh:
        head = fh.readline()
    if fmt == "auto":
        if "peptide_sequence" in head or "reading_frame" in head:
            fmt = "arriba"
        elif "FUSION_TRANSL" in head or "FusionName" in head:
            fmt = "starfusion"
        else:
            sys.exit(f"{path}: cannot tell the format from the header. Give "
                     f"--fusion-format arriba or starfusion. Arriba's "
                     f"fusions.tsv has a peptide_sequence column; "
                     f"STAR-Fusion's coding-effect table has FUSION_TRANSL.")
    f, counts = (parse_arriba(path) if fmt == "arriba"
                 else parse_starfusion(path))
    return f, counts, fmt


def main():
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--fusions", required=True,
                    help="Arriba fusions.tsv or STAR-Fusion coding-effect TSV")
    ap.add_argument("--fusion-format", default="auto",
                    choices=["auto", "arriba", "starfusion"])
    ap.add_argument("--min-confidence", default="",
                    choices=["", "low", "medium", "high"],
                    help="Arriba only: drop calls below this confidence")
    ap.add_argument("--proteome", help="reference proteome FASTA")
    ap.add_argument("--sixframe-fasta",
                    help="reference transcript nucleotide FASTA for the "
                         "six-frame half of the novelty check")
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
                         "fusion frameshift's novel tail IS an alternative "
                         "frame of "
                         "the reference transcript, so it is found by a "
                         "six-frame search every time. Dropping those "
                         "removes exactly the peptides this class exists to "
                         "find. The reason nothing translates that frame in "
                         "a normal cell is that no normal cell carries the "
                         "frameshift.")
    ap.add_argument("--lengths", default="9")
    ap.add_argument("--alleles", default="")
    ap.add_argument("--sample-id", "--patient", dest="patient",
                    default="")
    ap.add_argument("--expression",
                    help="TSV with gene_symbol and tpm, to fill the tpm "
                         "column. A fusion is given the higher TPM of its "
                         "two partners.")
    ap.add_argument("--flank-width", type=int, default=8)
    ap.add_argument("--out", default="candidates_fusion.tsv")
    ap.add_argument("--orf-fasta",
                    help="write each surviving fusion protein, for the "
                         "signal-peptide and ERAP1 steps")
    ap.add_argument("--report", default="")
    a = ap.parse_args()

    lengths = sorted({int(x) for x in a.lengths.split(",")})
    fusions, counts, fmt = read_fusions(a.fusions, a.fusion_format)
    log(f"{len(fusions):,} translatable fusions in {a.fusions} (read as {fmt})")
    for k, v in sorted(counts.items()):
        log(f"  {v:,} skipped: {k}")
    order = {"low": 0, "medium": 1, "high": 2}
    if a.min_confidence:
        keep = [f for f in fusions
                if order.get(f[5], 99) >= order[a.min_confidence]]
        log(f"  {len(fusions) - len(keep):,} dropped below "
            f"{a.min_confidence} confidence")
        fusions = keep
    if not fusions:
        sys.exit("no fusion with a translated protein, so there is nothing "
                 "to tile. Arriba only fills peptide_sequence for fusions it "
                 "can translate; STAR-Fusion needs the coding-effect table, "
                 "not the abridged one.")

    rows, prots, short = [], {}, 0
    for name, prot, bp, kind, coords, conf in fusions:
        stop = prot.find("*")
        prot = prot[:stop] if stop != -1 else prot
        if bp >= len(prot):
            short += 1
            continue
        oid = f"{name}|{coords}"
        prots[oid] = prot
        last = len(prot) - 1 if kind == "frameshift_fusion" else bp
        for L in lengths:
            # In-frame: every window that holds at least one residue from
            # each partner. Frameshift: every window touching the novel tail.
            lo = max(0, bp - L + 1)
            hi = min(len(prot) - L, last if kind == "frameshift_fusion"
                     else bp - 1)
            for start in range(lo, hi + 1):
                pep = prot[start:start + L]
                if len(pep) < L or set(pep) - AA:
                    continue
                rows.append({
                    "sample_id": a.patient, "peptide": pep,
                    "hla_allele": a.alleles, "gene": name, "tpm": "",
                    "origin": "fusion", "transcript": name,
                    "chrom": coords.split(":")[0] if ":" in coords else "",
                    "junction": coords, "strand": "", "frame": "",
                    "frame_support": kind, "biotype": "",
                    "n_flank": prot[max(0, start - a.flank_width):start],
                    "c_flank": prot[start + L:start + L + a.flank_width],
                    "junction_offset_in_peptide": bp - start,
                    "orf_id": oid})
    if short:
        log(f"  {short:,} fusions skipped: the breakpoint falls after a stop "
            f"codon in the fused protein")
    log(f"{len(rows):,} peptides before deduplication")

    seen, uniq = set(), []
    for r in rows:
        k = (r["peptide"], r["junction"])
        if k not in seen:
            seen.add(k)
            uniq.append(r)
    rows = uniq
    n_pre = len(rows)
    log(f"{n_pre:,} unique peptides before the novelty check")
    if not rows:
        sys.exit("no fusion peptides were produced")

    dropped, sixframe = set(), set()
    if a.reference_check != "none":
        if not a.proteome:
            sys.exit("--reference-check needs --proteome")
        peps = sorted({r["peptide"] for r in rows})
        log(f"novelty check against the proteome ({len(peps):,} peptides) …")
        hits = grep_hits(peps, a.proteome, protein=True)
        log(f"  {len(hits):,} found in the reference proteome")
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
            # A fusion has two partners and so two abundances. The higher one
            # is used: the transcript exists if either promoter is firing.
            parts = [p for p in r["gene"].replace("--", "\t").split("\t") if p]
            vals = [tpm[p] for p in parts if p in tpm]
            r["tpm"] = max(vals) if vals else ""
            w.writerow(r)
    log(f"wrote {a.out} ({len(rows):,} rows)")

    if a.orf_fasta:
        kept = {r["orf_id"] for r in rows if r.get("orf_id")}
        with open(a.orf_fasta, "w") as fh:
            for oid in sorted(kept):
                s = prots.get(oid)
                if not s:
                    continue
                fh.write(f">{oid}\n")
                for i in range(0, len(s), 60):
                    fh.write(s[i:i + 60] + "\n")
        log(f"wrote {a.orf_fasta} ({len(kept):,} fusion proteins)")

    if a.report:
        with open(a.report, "w") as fh:
            fh.write(f"fusion calls: {a.fusions} (read as {fmt})\n")
            fh.write(f"translatable fusions: {len(fusions):,}\n")
            for k, v in sorted(counts.items()):
                fh.write(f"  skipped, {k}: {v:,}\n")
            for k in ("inframe_fusion", "frameshift_fusion"):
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
            fh.write("\nthe fused protein is the caller's translation, not "
                     "ours: a wrong breakpoint or a wrong isoform there is a "
                     "wrong peptide here\n")
        log(f"wrote {a.report}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
