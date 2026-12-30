#!/usr/bin/env python3
"""Does MHCflurry's processing_score carry presentation signal, or MS signal?

The tool's guardrail 1 forbids using processing_score as the presence
probability, because it is trained to separate MS-detected ligands from
undetected peptides, which makes it circular for a tool whose question is
"what did the peptidome miss?".

This tests the guardrail rather than assuming it. The detectability training
set is 3,462 peptides that a positive class-I T cell assay proves are
presented, labelled by whether MS ever recovered them. So:

  - every one of the 3,462 is presented, whatever MS did;
  - 1,050 were recovered by MS, 2,412 were not.

If processing_score is a genuine presentation signal, it should separate
presented peptides from decoys about equally well in both strata. If it is
largely an MS-detection proxy, its advantage will sit in the recovered
stratum and shrink in the missed one -- and the missed stratum is the
population this tool exists to find.
"""
import csv
import math
import random
import sys


def auc(pos, neg):
    """Mann-Whitney U / |pos||neg|, ties counted as half."""
    if not pos or not neg:
        return float("nan")
    allv = sorted([(v, 1) for v in pos] + [(v, 0) for v in neg])
    # average ranks over ties
    ranks = {}
    i = 0
    while i < len(allv):
        j = i
        while j + 1 < len(allv) and allv[j + 1][0] == allv[i][0]:
            j += 1
        r = (i + j) / 2.0 + 1.0
        for k in range(i, j + 1):
            ranks[k] = r
        i = j + 1
    rsum = sum(ranks[k] for k, (_, lab) in enumerate(allv) if lab == 1)
    n1, n0 = len(pos), len(neg)
    return (rsum - n1 * (n1 + 1) / 2.0) / (n1 * n0)


def boot_ci(pos, neg, n=2000, seed=11):
    rng = random.Random(seed)
    vals = []
    for _ in range(n):
        p = [pos[rng.randrange(len(pos))] for _ in range(len(pos))]
        q = [neg[rng.randrange(len(neg))] for _ in range(len(neg))]
        vals.append(auc(p, q))
    vals.sort()
    return vals[int(0.025 * n)], vals[int(0.975 * n)]


def f(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return float("nan")


def main():
    lab = {}
    with open("labels.tsv") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            lab[r["peptide"]] = (r["presented"] == "1", r["ms_detected"])

    rows = []
    with open("scored.tsv") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            p = r["peptide"]
            if p not in lab:
                continue
            pres, ms = lab[p]
            rows.append({
                "peptide": p,
                "presented": pres,
                "ms": ms,
                "p_bind": f(r["p_bind"]),
                "processing": f(r["processing_score"]),
                "presentation": f(r["presentation_score"]),
                "p_detect": f(r["p_detect"]),
            })

    dec = [r for r in rows if not r["presented"]]
    det = [r for r in rows if r["presented"] and r["ms"] == "1"]
    mis = [r for r in rows if r["presented"] and r["ms"] == "0"]
    print(f"decoys {len(dec):,}   presented+MS-recovered {len(det):,}   "
          f"presented+MS-missed {len(mis):,}\n")

    print("AUC, presented vs decoy, by score and by stratum")
    print(f"{'score':<14}{'MS-recovered':>26}{'MS-missed':>26}{'gap':>10}")
    for key in ("p_bind", "processing", "presentation"):
        a1 = auc([r[key] for r in det], [r[key] for r in dec])
        c1 = boot_ci([r[key] for r in det], [r[key] for r in dec])
        a0 = auc([r[key] for r in mis], [r[key] for r in dec])
        c0 = boot_ci([r[key] for r in mis], [r[key] for r in dec])
        print(f"{key:<14}{a1:>8.3f} ({c1[0]:.3f}-{c1[1]:.3f}){'':>3}"
              f"{a0:>8.3f} ({c0[0]:.3f}-{c0[1]:.3f}){'':>3}{a1 - a0:>8.3f}")

    print("\nWeight sweep. score_w = p_bind^(1-w) * processing^w")
    print("AUC for separating presented peptides from decoys, per stratum.")
    print(f"{'w':>5}{'MS-recovered':>16}{'MS-missed':>14}")
    for w in (0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.7, 1.0):
        def sw(r):
            b = max(r["p_bind"], 1e-12)
            pr = max(r["processing"], 1e-12)
            return math.exp((1 - w) * math.log(b) + w * math.log(pr))
        a1 = auc([sw(r) for r in det], [sw(r) for r in dec])
        a0 = auc([sw(r) for r in mis], [sw(r) for r in dec])
        print(f"{w:>5.1f}{a1:>16.3f}{a0:>14.3f}")


if __name__ == "__main__":
    main()
