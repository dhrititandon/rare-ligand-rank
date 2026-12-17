"""NetCleave's pretrained MHC-I mass-spectrometry model, re-implemented in numpy.

The upstream package loads its .h5 through tensorflow/keras. The network is a
three-layer dense stack (336 -> 336 tanh -> 112 tanh -> 1 sigmoid), so the
weights can be applied directly and the 600 MB tensorflow dependency dropped.
Encoding follows predictor/predictions/predict_csv_or_fasta.py exactly:
7-mer context, cleavage after position 4, each residue replaced by the 48
QSAR descriptors standardised over the 20 amino acids (population sd, as
sklearn's StandardScaler uses).

Cite: Amengual-Rigo P, Guallar V. NetCleave. Sci Rep 2021;11:13126.
"""
from __future__ import annotations
import numpy as np, csv, os

AAS = "ACDEFGHIKLMNPQRSTVWY"


class NetCleave:
    def __init__(self, repo: str):
        import h5py
        qsar = os.path.join(repo, "predictor/ml_main/QSAR_table.csv")
        rows = {}
        with open(qsar) as fh:
            rd = csv.reader(fh)
            hdr = next(rd)
            for r in rd:
                rows[r[0]] = [float(x) for x in r[1:]]
        M = np.array([rows[a] for a in AAS], dtype=np.float64)
        # StandardScaler: mean 0, population sd 1, per descriptor column
        sd = M.std(axis=0)
        sd[sd == 0] = 1.0
        self.enc = {a: v for a, v in zip(AAS, (M - M.mean(axis=0)) / sd)}
        self.ndesc = M.shape[1]
        h5 = os.path.join(repo, "data/models/I_mass-spectrometry_HLA",
                          "I_mass-spectrometry_HLA_model.h5")
        with h5py.File(h5, "r") as f:
            self.W = [np.array(f["dense/dense/kernel:0"]),
                      np.array(f["dense_1/dense_1/kernel:0"]),
                      np.array(f["dense_2/dense_2/kernel:0"])]
            self.b = [np.array(f["dense/dense/bias:0"]),
                      np.array(f["dense_1/dense_1/bias:0"]),
                      np.array(f["dense_2/dense_2/bias:0"])]

    def encode(self, contexts):
        X = np.zeros((len(contexts), 7 * self.ndesc))
        for i, c in enumerate(contexts):
            for j, r in enumerate(c):
                X[i, j * self.ndesc:(j + 1) * self.ndesc] = self.enc[r]
        return X

    def predict(self, contexts):
        """contexts: 7-mers, cleavage between position 4 and 5 (1-based)."""
        if not contexts:
            return np.zeros(0)
        h = np.tanh(self.encode(contexts) @ self.W[0] + self.b[0])
        h = np.tanh(h @ self.W[1] + self.b[1])
        z = h @ self.W[2] + self.b[2]
        return (1.0 / (1.0 + np.exp(-z))).ravel()


def c_term_contexts(peptides, c_flanks):
    """7-mer context for the peptide's own C-terminal cleavage site.

    P4..P1 are the last four residues of the peptide; P1'..P3' the first three
    downstream residues. Returns (contexts, usable_mask): a peptide whose
    downstream flank is shorter than three residues, or which carries a
    non-standard residue, cannot be scored and is masked out rather than
    padded. Padding would invent a context and inflate the score, the same
    trap as an empty MHCflurry flank.
    """
    ctx, ok = [], []
    for p, c in zip(peptides, c_flanks):
        p = (p or "").upper(); c = (c or "").upper()
        if len(p) >= 4 and len(c) >= 3 and set(p[-4:] + c[:3]) <= set(AAS):
            ctx.append(p[-4:] + c[:3]); ok.append(True)
        else:
            ok.append(False)
    return ctx, np.array(ok)
