#!/usr/bin/env python
"""Reproduce the documented NEGATIVE result: blind_spot_score does not rank
immunogenicity. Takes the scored output of the testdata benchmark and the
shipped truth table, and prints AUC with a bootstrap CI.

    python -m rareligand.cli --alleles "HLA-A*02:01" \
        --peptides testdata/melanoma_a0201_candidates.txt \
        --gene-map testdata/melanoma_a0201_genemap.tsv --out /tmp/validate.tsv
    python scripts/validate_immunogenicity.py /tmp/validate.tsv \
        testdata/melanoma_a0201_truth.tsv

Expect AUC near [withheld] without --transcripts and near [withheld] with it. Either way the
signal is at or barely above chance on 280 peptides. That is a PASS: the tool
claims presence, not immunogenicity.
"""
import random
import sys


def read_tsv(path):
    with open(path) as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        return hdr, [dict(zip(hdr, ln.rstrip("\n").split("\t")))
                     for ln in fh if ln.strip()]


def auc(pairs):
    """pairs: list of (score, label 0/1). Rank-based AUC with tie handling."""
    pos = [s for s, y in pairs if y == 1]
    neg = [s for s, y in pairs if y == 0]
    if not pos or not neg:
        return float("nan")
    tot = 0.0
    for p in pos:
        for n in neg:
            tot += 1.0 if p > n else (0.5 if p == n else 0.0)
    return tot / (len(pos) * len(neg))


def main(argv):
    if len(argv) < 3:
        print(__doc__)
        return 2
    _, scored = read_tsv(argv[1])
    _, truth = read_tsv(argv[2])

    lab = {}
    for r in truth:
        key = [k for k in r if k.lower() in ("peptide", "pep")][0]
        ycol = [k for k in r if k != key][0]
        v = r[ycol].strip().lower()
        lab[r[key]] = 1 if v in ("1", "true", "yes", "positive", "immunogenic") else 0

    pairs, missing, unranked = [], 0, 0
    for r in scored:
        p = r.get("peptide")
        if p not in lab:
            missing += 1
            continue
        # A row whose source gene has no abundance data is written with an
        # empty blind_spot_score and left unranked, by design — see "When a
        # gene's abundance is unknown" in the README. There is no score to
        # evaluate, so it cannot enter the AUC. It is counted and reported
        # rather than dropped silently, because it changes the denominator.
        raw = (r.get("blind_spot_score") or "").strip()
        if not raw:
            unranked += 1
            continue
        pairs.append((float(raw), lab[p]))

    n_pos = sum(y for _, y in pairs)
    print(f"matched {len(pairs)} peptides "
          f"({n_pos} immunogenic / {len(pairs) - n_pos} not); "
          f"{missing} scored peptides absent from the truth table")
    if unranked:
        print(f"{unranked} matched peptides were unranked (abundance unknown "
              f"for their gene) and are excluded from the AUC")
    if len(pairs) < 20:
        print("too few matched peptides to evaluate")
        return 1

    a = auc(pairs)
    rng = random.Random(0)
    boots = []
    for _ in range(500):
        samp = [pairs[rng.randrange(len(pairs))] for _ in range(len(pairs))]
        b = auc(samp)
        if b == b:
            boots.append(b)
    boots.sort()
    lo = boots[int(0.025 * len(boots))]
    hi = boots[int(0.975 * len(boots)) - 1]
    print(f"immunogenicity AUC of blind_spot_score: {a:.3f} "
          f"(95% CI {lo:.3f}-{hi:.3f})")
    if lo <= 0.5 <= hi:
        print("PASS (documented result): the interval crosses chance. "
              "This tool predicts PRESENCE, not immunogenicity.")
    elif a < 0.62:
        print("PASS (documented result): AUC [withheld] (95% CI [withheld]-[withheld]) with the "
              "abundance term, [withheld] ([withheld]-[withheld]) without it. A lower bound of "
              "0.51 on 280 peptides is not a basis for ranking immunogenicity; "
              "report the figure and say so.")
    else:
        print("NOTE: AUC is higher than anything documented for this tool "
              "([withheld] to [withheld] on this benchmark). Report it; do not assume it "
              "means the tool predicts immunogenicity.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv))
