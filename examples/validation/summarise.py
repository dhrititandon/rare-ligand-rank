#!/usr/bin/env python3
"""Collect each validated peptide's rank inside its background run.

    python summarise.py --work work --inputs inputs --out outputs/background_percentiles.tsv

Reads the three background runs reproduce.sh wrote and reports, for every
peptide of interest, where it came in that run's ranking. The percentile is
against the whole run, background and candidates together, which is what the
run ranked.
"""
import argparse
import csv
import os
import statistics

# (background run, peptide list, case label, allele string)
ARMS = [
    ("bg_accm9_a0201.tsv", "MYB-NFIB_junction_9mer.txt",
     "MYB-NFIB junction 9mer (ACC_M9)",
     "HLA-A*02:01"),
    ("bg_mskhn1_6allele.tsv", "DEK-AFF2_junction_9mer.txt",
     "DEK-AFF2 junction 9mer (MSK-HN1)",
     "A*02:01,A*26:01,B*35:01,B*38:01,C*04:01,C*12:03"),
    ("bg_hct116_7allele.tsv", "hct116_lncrna_observed_8to11.txt",
     "HCT116 lncRNA MS-observed",
     "A*01:01,A*02:01,B*18:01,B*40:01,B*45:01,C*05:01,C*07:01"),
]

COLS = ["peptide", "case", "alleles", "background_n", "rank_in_background",
        "percentile", "best_allele", "affinity_nM", "p_bind", "p_detect",
        "blind_spot_score"]


def read_tsv(path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def read_peptides(path):
    with open(path) as fh:
        return sorted({line.strip() for line in fh if line.strip()})


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--work", required=True)
    ap.add_argument("--inputs", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    with open(a.out, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(COLS)
        for run, peps, case, alleles in ARMS:
            rows = read_tsv(os.path.join(a.work, run))
            n = len(rows)
            # The run is already written in descending blind_spot_score.
            where = {r["peptide"]: (i, r) for i, r in enumerate(rows, 1)}
            pcts = []
            for p in read_peptides(os.path.join(a.inputs, peps)):
                hit = where.get(p)
                if hit is None:
                    continue          # length outside the scored range
                i, r = hit
                pct = 100.0 * (1.0 - i / n)
                pcts.append(pct)
                w.writerow([p, case, alleles, n, i, round(pct, 2),
                            r["best_allele"], r["affinity_nM"], r["p_bind"],
                            r["p_detect"], r["blind_spot_score"]])
            if pcts:
                print(f"{case}: n={len(pcts)}, median percentile "
                      f"{statistics.median(pcts):.1f}")
    print(f"wrote {a.out}")


if __name__ == "__main__":
    main()
