"""The score.

    blind_spot_score = p_bind * (1 - p_detect) * expression_weight

A triage ranking for ordering a synthesis panel. Not a calibrated probability,
and not an immunogenicity call.
"""
from __future__ import annotations

import math
import sys
from typing import Sequence

STRONG_BINDER_RANK = 0.5   # MHCflurry percentile convention
EXPRESSION_CAP = 100.0


def p_bind_from_percentile(pct: float) -> float:
    """Affinity percentile rank -> 0-1 binding score.

    Anchored on the conventional cutoffs (2.0 binder, 0.5 strong binder)
    rather than an invented calibration.
    """
    if pct is None or (isinstance(pct, float) and math.isnan(pct)):
        return 0.0
    return 1.0 / (1.0 + (max(pct, 1e-6) / STRONG_BINDER_RANK) ** 1.5)


def expression_weight(tpm: float | None,
                      cap: float = EXPRESSION_CAP) -> float | None:
    """log-scaled abundance, capped. 0 TPM -> 0, at or above cap -> 1.

    An unknown abundance returns None, not a number. No value honestly stands
    in for it: 1.0 promotes a gene we know nothing about as hard as a
    maximally expressed one, and 0.0 buries it as if it were silent. The
    caller carries the None through as unknown. This is a different case from
    no transcript table being supplied at all, where the term drops out of the
    ranking for every peptide alike and the CLI says so.
    """
    if tpm is None or (isinstance(tpm, float) and math.isnan(tpm)):
        return None
    return math.log1p(min(max(tpm, 0.0), cap)) / math.log1p(cap)


def expression_weight_uncapped(tpm: float | None,
                               denom: float) -> float | None:
    """log-scaled abundance with no ceiling, normalised by `denom`.

    The capped form treats every gene at or above the cap as equally
    abundant, which discards the top of the range: at a cap of 100 a gene at
    100 TPM and one at 5,000 TPM are indistinguishable. On validation set B,
    8.1% of rows sit at or above the cap and are all tied at exactly 1.0.
    This form keeps the whole range.

    `denom` must be a property of the reference, such as the maximum or a high
    percentile of the transcript table, and must be recorded alongside the
    output. It must never be taken from the scored peptides: that would make
    the number a property of whichever candidates were in the batch, so the
    same gene would score differently in two runs and anyone diffing two panels
    would be reading an artefact. The ranking within one run is unaffected by
    the choice, since dividing every peptide's weight by the same constant
    scales every score alike; what changes the ranking is removing the ceiling,
    which is the point.

    Unknown abundance returns None, as in the capped form.
    """
    if tpm is None or (isinstance(tpm, float) and math.isnan(tpm)):
        return None
    d = math.log1p(max(denom, 1.0))
    return math.log1p(max(tpm, 0.0)) / d if d > 0 else 0.0


def run_mhcflurry(peptides: Sequence[str], alleles: Sequence[str],
                  n_flanks: Sequence[str] | None = None,
                  c_flanks: Sequence[str] | None = None):
    """Score peptides with MHCflurry's presentation predictor.

    `n_flanks` and `c_flanks` are the residues immediately before and after
    each peptide in its source protein, aligned to `peptides` element for
    element. When given, MHCflurry uses its with-flanks antigen-processing
    model instead of the no-flank one, so `processing_score` reflects whether
    the peptide can be cut out at all rather than only whether it binds.

    An empty string means "no flank here", which is the honest value at a
    protein terminus or an ORF whose boundary is unknown. The caller must not
    mix those into a flanked batch: an empty flank is not a neutral
    placeholder and only ever inflates the processing score. See `cli.py` and
    guardrail 7.
    """
    from mhcflurry import Class1PresentationPredictor
    peptides = list(peptides)
    kw = {}
    if n_flanks is not None or c_flanks is not None:
        n = list(n_flanks) if n_flanks is not None else [""] * len(peptides)
        c = list(c_flanks) if c_flanks is not None else [""] * len(peptides)
        if len(n) != len(peptides) or len(c) != len(peptides):
            raise ValueError("flank lists must be the same length as peptides")
        kw = {"n_flanks": n, "c_flanks": c}
        print(f"  scoring with the with-flanks processing model",
              file=sys.stderr)
    print(f"  scoring {len(peptides):,} peptides against "
          f"{len(alleles)} allele(s) with MHCflurry", file=sys.stderr)
    pred = Class1PresentationPredictor.load()
    df = pred.predict(peptides=peptides,
                      alleles={"sample": list(alleles)},
                      include_affinity_percentile=True,
                      verbose=0, **kw)
    return df


def percentile_column(df) -> str:
    for c in ("affinity_percentile", "best_allele_affinity_percentile"):
        if c in df.columns:
            return c
    raise KeyError("MHCflurry returned no affinity percentile column; "
                   "upgrade mhcflurry or drop --no-percentile")
