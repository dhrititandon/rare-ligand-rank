#!/usr/bin/env python3
"""Rebuild data/gene_aliases.tsv from the HGNC complete set.

    python scripts/fetch_gene_aliases.py [data/gene_aliases.tsv]

Why this exists. An expression table and a gene map are usually built at
different times against different HGNC releases, so a current symbol in the
gene map can be absent from the transcript table while the same gene sits there
under a previous symbol -- PHB1 as PHB, SKIC8 as WDR61, NUCLEOLIN as NCL. In
one validation pack that affected [withheld] genes and [withheld] rows. Resolving the symbol recovers the real TPM instead of inventing a
fallback for it.

The output keeps only the symbol columns: approved symbol, then its previous
and alias symbols pipe-joined. Roughly 0.7 MB, against 17 MB for the full set.
"""
import csv
import os
import sys
import urllib.request

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
URL = ("https://storage.googleapis.com/public-download-files/hgnc/"
       "tsv/tsv/hgnc_complete_set.txt")


def build(src_lines, out):
    rows = []
    for r in csv.DictReader(src_lines, delimiter="\t"):
        if r.get("status") != "Approved":
            continue
        sym = (r.get("symbol") or "").strip()
        if not sym:
            continue
        alts = set()
        for col in ("prev_symbol", "alias_symbol"):
            for a in (r.get(col) or "").split("|"):
                a = a.strip()
                if a and a != sym:
                    alts.add(a)
        if alts:
            rows.append((sym, "|".join(sorted(alts))))
    rows.sort()
    with open(out, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["symbol", "alt_symbols"])
        w.writerows(rows)
    return len(rows)


def main():
    out = sys.argv[1] if len(sys.argv) > 1 else os.path.join(
        HERE, "data", "gene_aliases.tsv")
    print(f"fetching {URL}", file=sys.stderr)
    with urllib.request.urlopen(URL, timeout=300) as fh:
        text = fh.read().decode("utf8", "replace")
    n = build(text.splitlines(), out)
    print(f"wrote {out}: {n:,} approved symbols carrying a previous or alias "
          f"symbol", file=sys.stderr)


if __name__ == "__main__":
    main()
