#!/usr/bin/env python3
"""Download the UniProt human reference proteome, for transcript-only mode.

    python scripts/fetch_proteome.py proteome/human.fasta.gz

Reviewed (Swiss-Prot) entries only by default: about 20,000 proteins, ~11 MB
gzipped. Pass --with-isoforms to include isoform sequences, or --unreviewed to
add TrEMBL, which is far larger and mostly predicted.

The file is deliberately NOT committed to the repository: it is a reference
dataset with its own licence and its own release cycle.
"""
import argparse
import gzip
import sys
import urllib.parse
import urllib.request

BASE = "https://rest.uniprot.org/uniprotkb/stream"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("out", help="output path, .fasta or .fasta.gz")
    ap.add_argument("--with-isoforms", action="store_true")
    ap.add_argument("--unreviewed", action="store_true",
                    help="include TrEMBL; much larger, mostly predicted")
    ap.add_argument("--proteome", default="UP000005640",
                    help="UniProt proteome id (default: human UP000005640)")
    a = ap.parse_args()

    q = f"proteome:{a.proteome}"
    if not a.unreviewed:
        q += " AND reviewed:true"
    params = {"query": q, "format": "fasta", "compressed": "true"}
    if a.with_isoforms:
        params["includeIsoform"] = "true"
    url = BASE + "?" + urllib.parse.urlencode(params)

    print(f"fetching {q}", file=sys.stderr)
    req = urllib.request.Request(url, headers={"Accept": "text/plain"})
    with urllib.request.urlopen(req, timeout=600) as r:
        data = r.read()

    if a.out.endswith(".gz"):
        with open(a.out, "wb") as fh:
            fh.write(data)
    else:
        with open(a.out, "wb") as fh:
            fh.write(gzip.decompress(data))

    text = gzip.decompress(data).decode("utf-8", "replace")
    n = text.count(">")
    with_gn = sum(1 for line in text.splitlines()
                  if line.startswith(">") and "GN=" in line)
    print(f"wrote {a.out}: {n:,} sequences, {with_gn:,} carry a gene symbol",
          file=sys.stderr)
    if with_gn < n * 0.5:
        print("WARNING: most entries have no GN= field, so gene-symbol "
              "matching against your expression table will be poor",
              file=sys.stderr)


if __name__ == "__main__":
    main()
