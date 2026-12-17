#!/usr/bin/env python3
"""Build a transcript nucleotide FASTA from a reference GTF plus a genome.

    python make_transcriptome.py \
        --reference-gtf gencode.v4x.annotation.gtf.gz \
        --genome        GRCh38.primary_assembly.genome.fa.gz \
        --out           gencode_transcripts.fa.gz

This is what --sixframe-fasta wants: the sequence of every annotated
transcript, which the reference check then translates in all six frames to
catch a "novel" peptide that is really sitting in an unannotated frame of an
ordinary transcript.

You can also download such a file from GENCODE directly, which is faster. Use
this when you want the FASTA to correspond exactly to the GTF you are diffing
against, which matters if your reference GTF is filtered, lifted over or
otherwise not the stock release.

Do NOT use the genome itself as --sixframe-fasta. Six frames of the whole
genome contain every peptide any transcript could ever produce, the real novel
ones included, so the check would drop everything.

Memory: one chromosome at a time, so a few hundred MB, not the whole genome.
Runtime on GRCh38 plus GENCODE is a few minutes, dominated by reading the
FASTA.
"""
from __future__ import annotations

import argparse
import gzip
import re
import sys
from collections import defaultdict

COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def opener(path, mode="rt"):
    return gzip.open(path, mode) if path.endswith(".gz") else open(path, mode)


def revcomp(s):
    return s.translate(COMP)[::-1]


def exons_by_chrom(path, feature="exon"):
    """-> {chrom: {transcript_id: (strand, gene, [(start, end), ...])}}"""
    out = defaultdict(dict)
    tid_re = re.compile(r'transcript_id "([^"]+)"')
    gn_re = re.compile(r'gene_name "([^"]+)"')
    n = 0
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
            d = out[f[0]]
            t = m.group(1)
            if t not in d:
                g = gn_re.search(f[8])
                d[t] = (f[6], g.group(1) if g else "", [])
            d[t][2].append((int(f[3]), int(f[4])))
            n += 1
    for c in out:
        for t in out[c]:
            out[c][t][2].sort()
    print(f"  {n:,} exon lines, "
          f"{sum(len(v) for v in out.values()):,} transcripts, "
          f"{len(out):,} sequences", file=sys.stderr)
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--reference-gtf", required=True)
    ap.add_argument("--genome", required=True)
    ap.add_argument("--out", required=True,
                    help="output FASTA; .gz is written gzipped")
    ap.add_argument("--feature", default="exon",
                    help="GTF feature to splice (default exon; CDS gives you "
                         "coding sequence only, which is a narrower check)")
    ap.add_argument("--line-width", type=int, default=60)
    a = ap.parse_args()

    print("reading the reference GTF …", file=sys.stderr)
    by_chrom = exons_by_chrom(a.reference_gtf, a.feature)

    written, skipped = 0, []
    out = opener(a.out, "wt")
    name, buf = None, []

    def emit(chrom, seq):
        nonlocal written
        tx = by_chrom.get(chrom)
        if not tx:
            return
        for t, (strand, gene, ex) in tx.items():
            if ex[-1][1] > len(seq):
                skipped.append(t)
                continue
            s = "".join(seq[st - 1:en] for st, en in ex)
            if strand == "-":
                s = revcomp(s)
            out.write(f">{t}{(' ' + gene) if gene else ''}\n")
            for i in range(0, len(s), a.line_width):
                out.write(s[i:i + a.line_width] + "\n")
            written += 1
        print(f"  {chrom}: {len(tx):,} transcripts", file=sys.stderr)

    print("streaming the genome …", file=sys.stderr)
    with opener(a.genome) as fh:
        for line in fh:
            if line[0] == ">":
                if name is not None:
                    emit(name, "".join(buf))
                name = line[1:].split()[0]
                buf = []
            else:
                buf.append(line.strip())
        if name is not None:
            emit(name, "".join(buf))
    out.close()

    missing = sorted(set(by_chrom) - set())
    print(f"wrote {a.out} ({written:,} transcripts)", file=sys.stderr)
    if skipped:
        print(f"  WARNING: {len(skipped):,} transcripts ran past the end of "
              f"their sequence and were skipped. That means the GTF and the "
              f"genome are different builds. Fix that before trusting any "
              f"of this: {skipped[:3]}", file=sys.stderr)
    if written == 0:
        sys.exit("no transcripts written: the GTF's sequence names do not "
                 "match the genome FASTA's. One of them probably uses "
                 "'1' where the other uses 'chr1'.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
