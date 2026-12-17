#!/usr/bin/env python3
"""Retrain the sequence CNN and re-export it to numpy. Needs PyTorch.

    python scripts/train_seqnet.py \
        --train data/detectability_train.tsv \
        --out data/seqnet_model.json

Trains one network per seed on the whole table, with an inner 15% validation
split for early stopping, then writes the weights as base64 float32 so that
scoring needs numpy alone. The Platt layer that maps the mean of the logistic
and CNN logits to a probability is fitted on out-of-fold predictions from both
models, five folds, so it is never fitted on its own output.
"""
import argparse, base64, csv, json, math, os, sys

import numpy as np
import torch
import torch.nn as nn
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from rareligand.detectability import FEATS, GLOBAL_FEATS, featurise

AAS = "ACDEFGHIKLMNPQRSTVWY"
AIDX = {a: i for i, a in enumerate(AAS)}
NSLOT, NHEAD, CH, HID = 11, 5, 64, 48
DEV = "cuda" if torch.cuda.is_available() else "cpu"
b64 = lambda a: base64.b64encode(np.ascontiguousarray(a, dtype=np.float32).tobytes()).decode()


def onehot(p):
    m = np.zeros((len(AAS), NSLOT), dtype=np.float32)
    for i, a in enumerate(p[:NHEAD]):
        if a in AIDX:
            m[AIDX[a], i] = 1.0
    tail = p[max(NHEAD, len(p) - (NSLOT - NHEAD)):]
    for j, a in enumerate(tail):
        if a in AIDX:
            m[AIDX[a], NSLOT - len(tail) + j] = 1.0
    return m


def auc(y, s):
    y = np.asarray(y); s = np.asarray(s, float)
    o = np.argsort(s, kind="mergesort"); ss = s[o]; r = np.empty(len(s)); i = 0
    while i < len(s):
        j = i
        while j + 1 < len(s) and ss[j + 1] == ss[i]:
            j += 1
        r[o[i:j + 1]] = 0.5 * (i + j) + 1.0
        i = j + 1
    n1 = y.sum(); n0 = len(y) - n1
    return (r[y == 1].sum() - n1 * (n1 + 1) / 2) / (n1 * n0)


class SeqCNN(nn.Module):
    def __init__(self, nglob, ch=CH, hid=HID, drop=0.35):
        super().__init__()
        self.conv = nn.Sequential(
            nn.Conv1d(len(AAS), ch, 3, padding=1), nn.BatchNorm1d(ch), nn.ReLU(),
            nn.Conv1d(ch, ch, 3, padding=1), nn.BatchNorm1d(ch), nn.ReLU())
        self.drop = nn.Dropout(drop)
        self.head = nn.Sequential(nn.Linear(2 * ch + nglob, hid), nn.ReLU(),
                                  nn.Dropout(drop), nn.Linear(hid, 1))

    def forward(self, s, g):
        h = self.conv(s)
        z = torch.cat([h.max(dim=2).values, h.mean(dim=2), g], dim=1)
        return self.head(self.drop(z)).squeeze(-1)


def train(S, G, y, idx, seed, epochs=120, patience=20):
    torch.manual_seed(seed); np.random.seed(seed)
    rng = np.random.default_rng(seed)
    order = rng.permutation(idx); cut = int(0.85 * len(order))
    fit_i, val_i = order[:cut], order[cut:]
    to = lambda a: torch.tensor(a, dtype=torch.float32, device=DEV)
    Si, Gi, yv = to(S), to(G), to(y.astype(np.float32))
    model = SeqCNN(G.shape[1]).to(DEV)
    pos = y[fit_i].mean()
    loss_fn = nn.BCEWithLogitsLoss(pos_weight=torch.tensor((1 - pos) / pos, device=DEV))
    opt = torch.optim.AdamW(model.parameters(), lr=3e-3, weight_decay=1e-3)
    sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=epochs)
    best, state, bad = -1.0, None, 0
    for _ in range(epochs):
        model.train()
        perm = rng.permutation(fit_i)
        for k in range(0, len(perm), 128):
            b = perm[k:k + 128]
            if len(b) < 4:
                continue
            opt.zero_grad()
            loss_fn(model(Si[b], Gi[b]), yv[b]).backward()
            opt.step()
        sched.step()
        model.eval()
        with torch.no_grad():
            a = auc(y[val_i], model(Si[val_i], Gi[val_i]).cpu().numpy())
        if a > best:
            best, bad = a, 0
            state = {k: v.detach().clone() for k, v in model.state_dict().items()}
        else:
            bad += 1
            if bad >= patience:
                break
    model.load_state_dict(state); model.eval()
    return model, best


def dump(model):
    sd = {k: v.cpu().numpy() for k, v in model.state_dict().items()}
    bn = lambda p: {"gamma": b64(sd[p + ".weight"]), "beta": b64(sd[p + ".bias"]),
                    "mean": b64(sd[p + ".running_mean"]), "var": b64(sd[p + ".running_var"])}
    return {"conv1_w": b64(sd["conv.0.weight"]), "conv1_b": b64(sd["conv.0.bias"]),
            "bn1": bn("conv.1"),
            "conv2_w": b64(sd["conv.3.weight"]), "conv2_b": b64(sd["conv.3.bias"]),
            "bn2": bn("conv.4"),
            "fc1_w": b64(sd["head.0.weight"]), "fc1_b": b64(sd["head.0.bias"]),
            "fc2_w": b64(sd["head.3.weight"]), "fc2_b": b64(sd["head.3.bias"])}


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--train", default="data/detectability_train.tsv")
    ap.add_argument("--out", default="data/seqnet_model.json")
    ap.add_argument("--seeds", default="0,1,2")
    a = ap.parse_args()
    seeds = [int(s) for s in a.seeds.split(",")]

    peps, y = [], []
    with open(a.train) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            peps.append(r["peptide"]); y.append(int(r["ms_detected"]))
    y = np.array(y)
    X = np.array([[featurise(p)[f] for f in FEATS] for p in peps], dtype=np.float32)
    G = np.array([[featurise(p)[f] for f in GLOBAL_FEATS] for p in peps], dtype=np.float32)
    S = np.stack([onehot(p) for p in peps])
    print(f"n={len(y)}, detected={y.sum()}, device {DEV}")

    # out-of-fold predictions from both models, for the Platt layer
    splits = list(StratifiedKFold(5, shuffle=True, random_state=0).split(X, y))
    mk = lambda: make_pipeline(StandardScaler(), LogisticRegression(max_iter=8000))
    p_log, p_cnn = np.zeros(len(y)), np.zeros(len(y))
    to = lambda arr: torch.tensor(arr, dtype=torch.float32, device=DEV)
    for n, (tr, te) in enumerate(splits, 1):
        m = mk(); m.fit(X[tr], y[tr]); p_log[te] = m.predict_proba(X[te])[:, 1]
        acc = np.zeros(len(te))
        for s in seeds:
            net, _ = train(S[tr], G[tr], y[tr], np.arange(len(tr)), s)
            with torch.no_grad():
                acc += 1 / (1 + np.exp(-net(to(S[te]), to(G[te])).cpu().numpy()))
        p_cnn[te] = acc / len(seeds)
        print(f"  fold {n}: fitted on {len(tr):,}, scored {len(te):,}")

    clip = lambda p: np.clip(p, 1e-6, 1 - 1e-6)
    lg = lambda p: np.log(clip(p) / (1 - clip(p)))
    z = ((lg(p_log) + lg(p_cnn)) / 2).reshape(-1, 1)
    platt = LogisticRegression(max_iter=5000).fit(z, y)
    print(f"out-of-fold AUC: logistic {auc(y, p_log):.4f}, CNN {auc(y, p_cnn):.4f}, "
          f"combined {auc(y, z.ravel()):.4f}")

    nets = []
    for s in seeds:
        net, best = train(S, G, y, np.arange(len(y)), s)
        print(f"  final seed {s}: inner-validation AUC {best:.3f}")
        nets.append(dump(net))

    spec = {"kind": "seqcnn-ensemble", "version": "1.2.0", "n_seeds": len(nets),
            "aas": AAS, "n_slots": NSLOT, "n_head": NHEAD,
            "global_feats": GLOBAL_FEATS, "channels": CH, "hidden": HID,
            "platt": {"a": float(platt.intercept_[0]), "b": float(platt.coef_[0][0])},
            "nets": nets}
    json.dump(spec, open(a.out, "w"))
    print(f"wrote {a.out} ({os.path.getsize(a.out)/1024:.0f} kB)")
    print("note: retraining changes p_detect; rerun scripts/selftest.py and "
          "update the figures in README.md and SKILL.md")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
