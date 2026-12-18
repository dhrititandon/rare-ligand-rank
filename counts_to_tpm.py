#!/usr/bin/env python3
"""Turn a matrix of raw read counts into TPM, using lengths from a GTF.

    python counts_to_tpm.py \
        --counts merged_counts.tsv \
        --gtf    GRCh38_GENCODE_rmsk_TE.gtf \
        --out    merged_tpm.tsv \
        --report merged_tpm_report.txt

Why this exists: the abundance term reads the number in the table as
abundance. Counts are not length-normalised, so a short feature with the same
number of reads as a long one looks less expressed than it is, and the ranking
inherits that. Transposable elements and lincRNAs are short and vary wildly in
length, so this matters most exactly where non-canonical candidates come from.

    TPM_i = (count_i / length_i) / sum_j(count_j / length_j) x 1e6

Lengths come from the GTF: for each transcript_id, the number of bases its
features cover, with overlapping features merged so a base is not counted
twice. That is the right denominator for a feature-count table such as
TEtranscripts' or featureCounts'.

What it does NOT do: correct for the fragment-length bias at the ends of short
features, and nothing here recovers the information lost when multi-mapping
reads were apportioned upstream. A TE count table is approximate before it
reaches this script, and converting it to TPM does not make it exact. It makes
it comparable between features of different length, which is what the ranking
needs.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import re
import sys
from collections import defaultdict


def opener(path):
    return (gzip.open(path, "rt") if str(path).endswith(".gz")
            else open(path, newline=""))


def log(*m):
    print(*m, file=sys.stderr)


def lengths_from_gtf(path, feature=""):
    """-> {transcript_id: covered bases}, overlapping features merged."""
    tid_re = re.compile(r'transcript_id "([^"]+)"')
    spans = defaultdict(list)
    seen_features = defaultdict(int)
    with opener(path) as fh:
        for line in fh:
            if not line or line[0] == "#":
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9:
                continue
            seen_features[f[2]] += 1
            if feature and f[2] != feature:
                continue
            m = tid_re.search(f[8])
            if not m:
                continue
            try:
                spans[m.group(1)].append((int(f[3]), int(f[4])))
            except ValueError:
                continue
    out = {}
    for t, iv in spans.items():
        iv.sort()
        total, cur_s, cur_e = 0, None, None
        for s, e in iv:
            if cur_e is None:
                cur_s, cur_e = s, e
            elif s <= cur_e + 1:
                cur_e = max(cur_e, e)
            else:
                total += cur_e - cur_s + 1
                cur_s, cur_e = s, e
        if cur_e is not None:
            total += cur_e - cur_s + 1
        out[t] = total
    return out, dict(seen_features)


def read_lengths_tsv(path):
    out = {}
    with opener(path) as fh:
        rdr = csv.reader(fh, delimiter="\t")
        for row in rdr:
            if len(row) < 2:
                continue
            try:
                out[row[0].strip()] = int(float(row[1]))
            except ValueError:
                continue          # header line
    return out


def main():
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--counts", required=True,
                    help="TSV/CSV: one id column, then one column per sample")
    ap.add_argument("--gtf",
                    help="annotation the ids come from, for the lengths. "
                         "Give this or --lengths.")
    ap.add_argument("--feature", default="",
                    help="GTF feature type to measure, e.g. exon. Default: "
                         "every feature that carries a transcript_id, which "
                         "is what a TE annotation needs.")
    ap.add_argument("--lengths",
                    help="TSV of id and length, if you would rather supply "
                         "them than have them read off a GTF")
    ap.add_argument("--min-length", type=int, default=50,
                    help="shortest feature to keep (default 50 bp). A "
                         "length of a few bases makes the division explode "
                         "and puts junk at the top of the ranking.")
    ap.add_argument("--keep-missing", action="store_true",
                    help="keep rows whose id has no length, with TPM left "
                         "empty, instead of dropping them")
    ap.add_argument("--out", required=True)
    ap.add_argument("--report", default="")
    a = ap.parse_args()

    if not (a.gtf or a.lengths):
        sys.exit("give --gtf or --lengths: TPM cannot be computed without "
                 "the length of each feature")

    lens, feats = ({}, {})
    if a.gtf:
        lens, feats = lengths_from_gtf(a.gtf, a.feature)
        log(f"{len(lens):,} transcript ids with a length in {a.gtf}")
        if feats:
            log("  features in that GTF: "
                + ", ".join(f"{k} {v:,}" for k, v in
                            sorted(feats.items(), key=lambda kv: -kv[1])[:6]))
        if not lens:
            sys.exit(f"{a.gtf}: no feature carried a transcript_id"
                     + (f' of type {a.feature}' if a.feature else "")
                     + ". Check --feature, or supply --lengths.")
    if a.lengths:
        lens.update(read_lengths_tsv(a.lengths))

    with opener(a.counts) as fh:
        head = fh.readline()
    delim = "\t" if "\t" in head else ("," if "," in head else None)
    if delim is None:
        sys.exit(f"{a.counts}: could not tell the delimiter from the header")

    with opener(a.counts) as fh:
        rdr = csv.DictReader(fh, delimiter=delim)
        cols = [c for c in (rdr.fieldnames or []) if c is not None]
        if not cols:
            sys.exit(f"{a.counts}: no header line")
        idcol = cols[0]
        samples = cols[1:]
        rows = []
        for r in rdr:
            key = (r.get(idcol) or "").strip()
            if not key:
                continue
            vals = {}
            for s in samples:
                try:
                    vals[s] = float((r.get(s) or "").strip())
                except ValueError:
                    vals[s] = None
            rows.append((key, vals))
    log(f"{len(rows):,} rows and {len(samples)} samples in {a.counts}")
    log(f"  id column: {idcol}; samples: {', '.join(samples)}")

    looks_like_counts = sum(
        1 for _k, v in rows[:2000]
        for x in v.values() if x is not None and x == int(x))
    total_vals = sum(1 for _k, v in rows[:2000]
                     for x in v.values() if x is not None) or 1
    if looks_like_counts / total_vals < 0.9:
        log("  NOTE: most values are not whole numbers, so this may already "
            "be TPM or FPKM. Converting again would be wrong. Check before "
            "using the output.")

    missing = [k for k, _ in rows if k not in lens]
    short = [k for k, _ in rows if lens.get(k, 0) < a.min_length
             and k in lens]
    if missing:
        log(f"  {len(missing):,} ids have no length in the annotation, e.g. "
            f"{', '.join(missing[:3])}")
        if not a.keep_missing:
            log("    dropped. --keep-missing writes them with an empty TPM.")
    if short:
        log(f"  {len(short):,} features are shorter than {a.min_length} bp "
            f"and were dropped")

    usable = [(k, v) for k, v in rows
              if k in lens and lens[k] >= a.min_length]
    if not usable:
        sys.exit("no row had a usable length. The commonest cause is that "
                 "the count table and the GTF use different id styles: "
                 "compare an id from each by eye before going further.")

    # per-sample scaling: rate = count / kb, then share of the total rate
    tpm = {k: {} for k, _ in usable}
    for s in samples:
        rates = {k: (v[s] / (lens[k] / 1000.0))
                 for k, v in usable if v.get(s) is not None}
        denom = sum(rates.values())
        if denom <= 0:
            log(f"  WARNING: sample {s} has no positive counts; its TPM "
                f"column is all zero")
        for k, _v in usable:
            r_ = rates.get(k)
            tpm[k][s] = (0.0 if denom <= 0 or r_ is None
                         else r_ / denom * 1e6)

    with open(a.out, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow([idcol] + samples)
        for k, _v in usable:
            w.writerow([k] + [f"{tpm[k][s]:.4f}" for s in samples])
        if a.keep_missing:
            for k, _v in rows:
                if k not in tpm:
                    w.writerow([k] + [""] * len(samples))
    log(f"wrote {a.out} ({len(usable):,} rows)")
    for s in samples[:12]:
        col = sorted((tpm[k][s] for k, _v in usable), reverse=True)
        log(f"  {s}: highest {col[0]:,.1f} TPM, "
            f"{sum(1 for x in col if x >= 1):,} features at or above 1 TPM")

    if a.report:
        with open(a.report, "w") as fh:
            fh.write(f"counts: {a.counts}\n")
            fh.write(f"lengths from: {a.gtf or a.lengths}"
                     f"{' feature ' + a.feature if a.feature else ''}\n")
            fh.write(f"rows in: {len(rows):,}\nrows out: {len(usable):,}\n")
            fh.write(f"no length in the annotation: {len(missing):,}\n")
            fh.write(f"shorter than {a.min_length} bp: {len(short):,}\n")
            fh.write("\nTPM is count/length normalised to a million per "
                     "sample. It makes features of different length "
                     "comparable. It does not undo how multi-mapping reads "
                     "were apportioned upstream, which for a TE table is the "
                     "larger uncertainty.\n")
            if missing:
                fh.write("\nids with no length (first 50):\n")
                for k in missing[:50]:
                    fh.write(f"  {k}\n")
        log(f"wrote {a.report}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
