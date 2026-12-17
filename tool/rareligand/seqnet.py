"""Sequence CNN, in numpy. No torch at scoring time.

The network was trained in PyTorch on the 3,462-row elution table and its
weights exported; this module runs the forward pass with numpy alone, so the
skill's install stays `mhcflurry, numpy, pandas`. Three seeds were trained and
their logits are averaged, which makes the output deterministic.

Architecture, for the record:
  input   20 amino-acid channels x 11 anchor-aligned slots (first 5 residues
          left-aligned, last 6 right-aligned, gap in the middle for 8-10mers)
  conv1   20 -> 64, kernel 3, pad 1, batch norm, ReLU
  conv2   64 -> 64, kernel 3, pad 1, batch norm, ReLU
  pool    channel-wise max and mean, concatenated -> 128
  head    [128 + 9 global features] -> 48 -> ReLU -> 1
"""
from __future__ import annotations

import base64
import json
import math
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
DEFAULT_SEQNET = os.path.join(HERE, "..", "data", "seqnet_model.json")


def _unb64(s, shape):
    return np.frombuffer(base64.b64decode(s), dtype=np.float32).reshape(shape)


class SeqNet:
    """The exported sequence CNN ensemble."""

    def __init__(self, spec):
        self.aas = spec["aas"]
        self.aidx = {a: i for i, a in enumerate(self.aas)}
        self.n_slots = spec["n_slots"]
        self.n_head = spec["n_head"]
        self.global_feats = spec["global_feats"]
        self.platt_a = spec["platt"]["a"]
        self.platt_b = spec["platt"]["b"]
        ch, hid, na, ng = spec["channels"], spec["hidden"], len(self.aas), len(self.global_feats)
        self.nets = []
        for n in spec["nets"]:
            self.nets.append({
                "conv1_w": _unb64(n["conv1_w"], (ch, na, 3)),
                "conv1_b": _unb64(n["conv1_b"], (ch,)),
                "bn1": {k: _unb64(v, (ch,)) for k, v in n["bn1"].items()},
                "conv2_w": _unb64(n["conv2_w"], (ch, ch, 3)),
                "conv2_b": _unb64(n["conv2_b"], (ch,)),
                "bn2": {k: _unb64(v, (ch,)) for k, v in n["bn2"].items()},
                "fc1_w": _unb64(n["fc1_w"], (hid, 2 * ch + ng)),
                "fc1_b": _unb64(n["fc1_b"], (hid,)),
                "fc2_w": _unb64(n["fc2_w"], (1, hid)),
                "fc2_b": _unb64(n["fc2_b"], (1,)),
            })

    @classmethod
    def load(cls, path=None):
        with open(path or os.path.normpath(DEFAULT_SEQNET)) as fh:
            return cls(json.load(fh))

    # ------------------------------------------------------------------ encode
    def encode(self, peptide):
        """Anchor-aligned one-hot, (20, n_slots)."""
        seq = peptide.strip().upper()
        m = np.zeros((len(self.aas), self.n_slots), dtype=np.float32)
        for i, a in enumerate(seq[:self.n_head]):
            if a in self.aidx:
                m[self.aidx[a], i] = 1.0
        tail = seq[max(self.n_head, len(seq) - (self.n_slots - self.n_head)):]
        for j, a in enumerate(tail):
            if a in self.aidx:
                m[self.aidx[a], self.n_slots - len(tail) + j] = 1.0
        return m

    # ----------------------------------------------------------------- forward
    @staticmethod
    def _conv1d(x, w, b):
        """x (N, Cin, L) with pad 1, w (Cout, Cin, 3). Returns (N, Cout, L)."""
        xp = np.pad(x, ((0, 0), (0, 0), (1, 1)))
        wins = np.stack([xp[:, :, k:k + x.shape[2]] for k in range(3)], axis=-1)
        return np.einsum("nclk,ock->nol", wins, w) + b[None, :, None]

    @staticmethod
    def _bn(x, p, eps=1e-5):
        s = p["gamma"] / np.sqrt(p["var"] + eps)
        return x * s[None, :, None] + (p["beta"] - p["mean"] * s)[None, :, None]

    def _logit_one_net(self, n, seqs, globs):
        h = np.maximum(self._bn(self._conv1d(seqs, n["conv1_w"], n["conv1_b"]), n["bn1"]), 0.0)
        h = np.maximum(self._bn(self._conv1d(h, n["conv2_w"], n["conv2_b"]), n["bn2"]), 0.0)
        z = np.concatenate([h.max(axis=2), h.mean(axis=2), globs], axis=1)
        z = np.maximum(z @ n["fc1_w"].T + n["fc1_b"], 0.0)
        return (z @ n["fc2_w"].T + n["fc2_b"]).ravel()

    def logits(self, peptides, global_matrix):
        """Mean logit over the ensemble, one value per peptide."""
        seqs = np.stack([self.encode(p) for p in peptides]).astype(np.float32)
        globs = np.asarray(global_matrix, dtype=np.float32)
        return np.mean([self._logit_one_net(n, seqs, globs) for n in self.nets], axis=0)

    # ------------------------------------------------------------- calibration
    def combine(self, logistic_p, cnn_logit):
        """Mean of the two logits, through the Platt layer, as a probability."""
        q = min(max(float(logistic_p), 1e-6), 1 - 1e-6)
        z = 0.5 * (math.log(q / (1 - q)) + float(cnn_logit))
        return 1.0 / (1.0 + math.exp(-(self.platt_a + self.platt_b * z)))
