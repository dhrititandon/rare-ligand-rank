#!/usr/bin/env python3
"""Refit the detectability model and write data/detectability_model.json.

    python scripts/train_detectability.py [data/detectability_train.tsv]

Needs scikit-learn (requirements-train.txt). Prints cross-validated AUC with a
bootstrap interval and the standardised coefficients, so a refit that has
drifted is visible rather than silent.

To rebuild the training table from IEDB/CEDAR first, see
scripts/pull_detectability.py.
"""
import json
import os
import sys

import numpy as np
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import StratifiedKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, HERE)
from rareligand.detectability import FEATS, featurise, read_training_table  # noqa: E402


def matrix(peps):
    return np.array([[featurise(p)[f] for f in FEATS] for p in peps])


def main():
    src = sys.argv[1] if len(sys.argv) > 1 else os.path.join(
        HERE, "data", "detectability_train.tsv")
    out = sys.argv[2] if len(sys.argv) > 2 else os.path.join(
        HERE, "data", "detectability_model.json")

    peps, y = read_training_table(src)
    X, y = matrix(peps), np.array(y)
    print(f"n={len(y)}  detected={y.sum()} ({y.mean():.1%})")

    oof = np.zeros(len(y))
    for tr, te in StratifiedKFold(5, shuffle=True, random_state=0).split(X, y):
        m = make_pipeline(StandardScaler(), LogisticRegression(max_iter=2000))
        m.fit(X[tr], y[tr])
        oof[te] = m.predict_proba(X[te])[:, 1]
    auc = roc_auc_score(y, oof)

    rng = np.random.default_rng(0)
    bs = []
    for _ in range(2000):
        i = rng.integers(0, len(y), len(y))
        if len(set(y[i])) > 1:
            bs.append(roc_auc_score(y[i], oof[i]))
    lo, hi = np.percentile(bs, [2.5, 97.5])
    print(f"5-fold CV AUC {auc:.3f} (95% CI {lo:.3f}-{hi:.3f})")

    final = make_pipeline(StandardScaler(),
                          LogisticRegression(max_iter=2000)).fit(X, y)
    lr = final.named_steps["logisticregression"]
    scaler = final.named_steps["standardscaler"]
    print("\nstandardised coefficients (positive = easier for MS to see):")
    for f, c in sorted(zip(FEATS, lr.coef_[0]), key=lambda kv: -abs(kv[1])):
        print(f"  {f:<20} {c:+.3f}")

    spec = {
        "feats": FEATS,
        "coef": lr.coef_[0].tolist(),
        "intercept": float(lr.intercept_[0]),
        "mean": scaler.mean_.tolist(),
        "scale": scaler.scale_.tolist(),
        "cv_auc": float(auc),
        "cv_ci": [float(lo), float(hi)],
        "n": int(len(y)),
        "n_detected": int(y.sum()),
        "source": os.path.basename(src),
    }
    with open(out, "w") as fh:
        json.dump(spec, fh, indent=1)
    print(f"\nwrote {out}")


if __name__ == "__main__":
    main()
