"""P(MS detects a peptide | that peptide is presented), from composition.

The model ships fitted, in ``data/detectability_model.json``. Retraining is
``scripts/train_detectability.py``.

Training design. Every peptide with a positive human class-I T cell assay is,
by construction, presented somewhere. Split that set by whether any human
class-I ligand-elution record has ever recovered it. Both classes are
presented, so the only thing that differs between them is detection: the model
cannot learn immunology from this label, which is the point.
"""
from __future__ import annotations

import csv
import json
import math
import os
from typing import Iterable, Sequence

KD = {
    "A": 1.8, "R": -4.5, "N": -3.5, "D": -3.5, "C": 2.5, "Q": -3.5, "E": -3.5,
    "G": -0.4, "H": -3.2, "I": 4.5, "L": 3.8, "K": -3.9, "M": 1.9, "F": 2.8,
    "P": -1.6, "S": -0.8, "T": -0.7, "W": -0.9, "Y": -1.3, "V": 4.2,
}

AAS = "ACDEFGHIKLMNPQRSTVWY"

# nine global descriptors of the whole peptide
GLOBAL_FEATS = [
    "length", "gravy", "n_cys", "has_trp", "has_met",
    "frac_hydrophobic", "frac_aromatic", "net_charge", "frac_polar",
]

# one-hot identity of the residues at P1, P2 and the C-terminus. These are the
# positions that drive ionisation and fragmentation: a C-terminal lysine or
# arginine carries a mobile proton, aromatic C-termini aid retention. The gain
# is not the MHC anchor motif in disguise -- it survives conditioning on the
# restricting allele and holds within HLA-A*02:01 alone.
POSITION_FEATS = [f"{tag}_{a}" for tag in ("P1", "P2", "PC") for a in AAS]

FEATS = GLOBAL_FEATS + POSITION_FEATS

DEFAULT_MODEL = os.path.join(
    os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
    "data", "detectability_model.json",
)


def featurise(seq: str) -> dict:
    n = len(seq)
    f = {
        "length": float(n),
        "gravy": sum(KD.get(c, 0.0) for c in seq) / n,
        "n_cys": float(seq.count("C")),
        "has_trp": float("W" in seq),
        "has_met": float("M" in seq),
        "frac_hydrophobic": sum(c in "AILMFWVY" for c in seq) / n,
        "frac_aromatic": sum(c in "FWY" for c in seq) / n,
        "net_charge": float(sum(c in "KR" for c in seq)
                            + 0.1 * seq.count("H")
                            - sum(c in "DE" for c in seq)),
        "frac_polar": sum(c in "STNQ" for c in seq) / n,
    }
    for tag, pos in (("P1", 0), ("P2", 1), ("PC", -1)):
        here = seq[pos]
        for a in AAS:
            f[f"{tag}_{a}"] = 1.0 if here == a else 0.0
    return f


class DetectabilityModel:
    """Fitted logistic model. Pure Python: scoring needs no scikit-learn."""

    def __init__(self, spec: dict, seqnet=None):
        self.feats: Sequence[str] = spec["feats"]
        self.coef: Sequence[float] = spec["coef"]
        self.intercept: float = spec["intercept"]
        self.mean: Sequence[float] = spec["mean"]
        self.scale: Sequence[float] = spec["scale"]
        self.spec = spec
        self.seqnet = seqnet

    @classmethod
    def load(cls, path: str | None = None, use_seqnet: bool = True,
             seqnet_path: str | None = None) -> "DetectabilityModel":
        """Load the logistic model, and the sequence CNN alongside it if present.

        The two are combined as the mean of their logits, through a Platt layer
        fitted out of fold. Pass use_seqnet=False for the logistic model alone.
        """
        with open(path or DEFAULT_MODEL) as fh:
            spec = json.load(fh)
        net = None
        if use_seqnet:
            try:
                from .seqnet import SeqNet
                net = SeqNet.load(seqnet_path)
            except (OSError, ValueError, ImportError, KeyError):
                net = None
        return cls(spec, seqnet=net)

    def p_logistic(self, peptides: Iterable[str]) -> list[float]:
        """The 69-feature logistic term on its own."""
        out = []
        for seq in peptides:
            f = featurise(seq)
            z = self.intercept
            for name, c, m, s in zip(self.feats, self.coef, self.mean, self.scale):
                z += c * ((f[name] - m) / s)
            out.append(1.0 / (1.0 + math.exp(-z)))
        return out

    def p_detect(self, peptides: Iterable[str]) -> list[float]:
        """Probability of MS recovery: the ensemble when the CNN is available."""
        peps = list(peptides)
        base = self.p_logistic(peps)
        if self.seqnet is None or not peps:
            return base
        glob = [[featurise(s)[f] for f in self.seqnet.global_feats] for s in peps]
        logits = self.seqnet.logits(peps, glob)
        return [self.seqnet.combine(b, z) for b, z in zip(base, logits)]

    def provenance(self) -> str:
        s = self.spec
        fmt = lambda v: "n/a" if v is None else f"{v:.3f}"
        ci = lambda v: "n/a" if not v else f"{v[0]:.3f}-{v[1]:.3f}"
        if self.seqnet is None:
            return (f"detectability model: logistic alone, n={s.get('n')}, "
                    f"detected={s.get('n_detected')}, "
                    f"5-fold CV AUC {fmt(s.get('cv_auc'))} "
                    f"(95% CI {ci(s.get('cv_ci'))})")
        e = s.get("ensemble") or {}
        return (f"detectability model: 69-feature logistic + sequence CNN "
                f"({len(self.seqnet.nets)} seeds), mean logit through a Platt layer, "
                f"n={s.get('n')}, detected={s.get('n_detected')}, "
                f"5-fold OOF AUC {fmt(e.get('cv_auc'))} "
                f"(95% CI {ci(e.get('cv_ci'))})")


def read_training_table(path: str):
    peps, y = [], []
    with open(path) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            peps.append(row["peptide"])
            y.append(int(row["ms_detected"]))
    return peps, y
