#!/usr/bin/env python3
"""Build a normals junction panel for --known-junctions.

Two sources, because you may have either.

GTEx junction table (recommended, covers 50-odd tissues):

    python known_junctions.py --gtex GTEx_Analysis_v10_STARv2.7.10a_junctions.gct.gz \\
        --min-reads 5 --min-samples 10 --out gtex_junctions.tsv

Your own normals, as STAR SJ.out.tab files (one per sample):

    python known_junctions.py --star normals/*/SJ.out.tab \\
        --min-reads 5 --min-samples 2 --out normal_junctions.tsv

Both write the same three-column file, chrom / intron start / intron end,
1-based and inclusive, which is what `--junction-coords intron1` expects and
is the default. Feed it straight to novel_peptides.py or run_pipeline.py.

Why the thresholds matter
-------------------------
A junction seen on one read in one sample is noise, and the point of this file
is to decide what counts as "normal tissue does this too". Set it too loose
and you subtract real tumour junctions; too strict and you keep ordinary
splicing nobody annotated, which is the failure mode this file exists to fix.
--min-reads 5 in --min-samples 10 of a few hundred GTEx samples is a defensible
starting point, not a validated one. Say which you used.

What this does not fix
----------------------
A junction absent from every normal you looked at is still only absent from
the tissues you looked at. GTEx has no sample of the tissue your tumour came
from in its pre-malignant state. This narrows the claim from "not annotated"
to "not seen in normal tissue", which is a real improvement and still not
"tumour-specific".
"""
from __future__ import annotations

import argparse
import gzip
import os
import re
import sys

ID_RE = re.compile(r"^([A-Za-z0-9._]+)_(\d+)_(\d+)$")


def opener(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def from_gtex(path, min_reads, min_samples, log):
    """Stream a GCT of junction read counts. -> {(chrom, start, end)}"""
    keep, seen, bad = set(), 0, 0
    with opener(path) as fh:
        first = fh.readline()
        if not first.startswith("#1."):
            log(f"  note: {os.path.basename(path)} does not start with a GCT "
                f"version line. Reading it as a plain table.")
            fh.seek(0)
            header = fh.readline()
        else:
            fh.readline()              # the "nrows ncols" line
            header = fh.readline()
        ncol = len(header.rstrip("\n").split("\t"))
        log(f"  {ncol - 2:,} sample columns")
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 3:
                continue
            m = ID_RE.match(f[0])
            if not m:
                bad += 1
                continue
            seen += 1
            n = 0
            for v in f[2:]:
                if v and v != "0":
                    try:
                        if float(v) >= min_reads:
                            n += 1
                            if n >= min_samples:
                                break
                    except ValueError:
                        pass
            if n >= min_samples:
                keep.add((m.group(1), int(m.group(2)), int(m.group(3))))
            if seen % 50000 == 0:
                log(f"  {seen:,} junctions read, {len(keep):,} kept")
    if bad:
        log(f"  {bad:,} rows had an id this script could not parse as "
            f"chrom_start_end and were skipped")
    return keep


def from_star(paths, min_reads, min_samples, log):
    """SJ.out.tab: chrom, intron start, intron end, strand, motif, ... , unique reads."""
    count = {}
    for p in paths:
        n = 0
        with opener(p) as fh:
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if len(f) < 7:
                    continue
                try:
                    key = (f[0], int(f[1]), int(f[2]))
                    uniq = int(f[6])
                except ValueError:
                    continue
                if uniq >= min_reads:
                    count[key] = count.get(key, 0) + 1
                    n += 1
        log(f"  {os.path.basename(os.path.dirname(p)) or p}: {n:,} junctions "
            f"at or above {min_reads} unique reads")
    return {k for k, v in count.items() if v >= min_samples}


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    src = ap.add_mutually_exclusive_group(required=True)
    src.add_argument("--gtex", help="GTEx junction .gct or .gct.gz")
    src.add_argument("--star", nargs="+", help="one or more SJ.out.tab files")
    ap.add_argument("--min-reads", type=int, default=5,
                    help="reads in a sample for that sample to count "
                         "(default 5)")
    ap.add_argument("--min-samples", type=int, default=10,
                    help="samples that must clear --min-reads (default 10; "
                         "use 2 or so for a handful of your own normals)")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    log = lambda *m: print(*m, file=sys.stderr)

    if a.gtex:
        log(f"reading {a.gtex} …")
        js = from_gtex(a.gtex, a.min_reads, a.min_samples, log)
    else:
        log(f"reading {len(a.star)} STAR junction file(s) …")
        js = from_star(a.star, a.min_reads, a.min_samples, log)

    with open(a.out, "w") as fh:
        fh.write(f"# junctions seen with >= {a.min_reads} reads in "
                 f">= {a.min_samples} samples\n")
        fh.write("# chrom\tintron_start\tintron_end  (1-based inclusive; "
                 "use --junction-coords intron1)\n")
        for c, s_, e_ in sorted(js):
            fh.write(f"{c}\t{s_}\t{e_}\n")
    log(f"wrote {a.out} ({len(js):,} junctions)")
    if not js:
        sys.exit("no junctions passed the thresholds. Lower --min-samples, "
                 "or check that the input is what you think it is.")
    log("Pass this with --known-junctions. The run will print what fraction "
        "of reference junctions it covers; if that is low, the coordinate "
        "convention is wrong, not the biology.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
