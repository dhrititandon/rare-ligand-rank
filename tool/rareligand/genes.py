"""Gene symbol resolution against a transcript abundance table.

A gene map and an expression table are usually built against different HGNC
releases, so a current symbol can be missing from the transcript table while
the same gene sits there under a previous symbol. Looking the symbol up naively
then yields no TPM, and whatever the caller does with that absence is a guess
about a gene whose abundance is on disk all along.

``GeneResolver`` tries the symbol, then its previous and alias symbols from
``data/gene_aliases.tsv`` (rebuild with ``scripts/fetch_gene_aliases.py``).
A symbol it still cannot place returns ``None``, which the caller must carry
through as unknown rather than as any particular abundance.
"""
from __future__ import annotations

import csv
import os
from typing import Mapping

DEFAULT_ALIASES = os.path.join(
    os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
    "data", "gene_aliases.tsv",
)


def load_aliases(path: str = DEFAULT_ALIASES) -> dict[str, list[str]]:
    """{approved symbol: [previous and alias symbols]}. Missing file -> {}."""
    if not os.path.exists(path):
        return {}
    out: dict[str, list[str]] = {}
    with open(path) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            sym = (row.get("symbol") or "").strip()
            alts = [a for a in (row.get("alt_symbols") or "").split("|") if a]
            if sym and alts:
                out[sym] = alts
    return out


class GeneResolver:
    """Look a gene symbol up in a TPM table, through symbol history.

    >>> r = GeneResolver({"PHB": 46.9}, {"PHB1": ["PHB"]})
    >>> r.tpm("PHB1")
    46.9
    >>> r.tpm("NOT_A_GENE") is None
    True
    >>> sorted(r.renamed.items())
    [('PHB1', 'PHB')]
    >>> sorted(r.unresolved)
    ['NOT_A_GENE']
    """

    def __init__(self, gene_tpm: Mapping[str, float],
                 aliases: Mapping[str, list[str]] | None = None):
        self.gene_tpm = gene_tpm
        self.aliases = dict(aliases) if aliases is not None else load_aliases()
        # any previous or alias symbol -> the approved symbols carrying it,
        # so a gene map holding an *old* symbol resolves forward too
        self.by_alt: dict[str, list[str]] = {}
        for sym, alts in self.aliases.items():
            for a in alts:
                self.by_alt.setdefault(a, []).append(sym)
        self.renamed: dict[str, str] = {}
        self.unresolved: set[str] = set()
        self._cache: dict[str, float | None] = {}

    def tpm(self, gene: str | None) -> float | None:
        """TPM for this symbol, or None if it cannot be placed at all."""
        if not gene:
            return None
        if gene in self._cache:
            return self._cache[gene]
        found = self._lookup(gene)
        self._cache[gene] = found
        return found

    def _lookup(self, gene: str) -> float | None:
        direct = self.gene_tpm.get(gene)
        if direct is not None:
            return direct
        for alt in self.aliases.get(gene, ()):
            v = self.gene_tpm.get(alt)
            if v is not None:
                self.renamed[gene] = alt
                return v
        for approved in self.by_alt.get(gene, ()):
            v = self.gene_tpm.get(approved)
            if v is not None:
                self.renamed[gene] = approved
                return v
        self.unresolved.add(gene)
        return None

    def report(self) -> list[str]:
        """Lines for stderr. Empty when every symbol was found directly."""
        lines = []
        if self.renamed:
            ex = ", ".join(f"{k} as {v}" for k, v in
                           sorted(self.renamed.items())[:6])
            more = "" if len(self.renamed) <= 6 else \
                f", and {len(self.renamed) - 6} more"
            lines.append(f"  resolved {len(self.renamed)} gene symbol(s) "
                         f"through HGNC symbol history: {ex}{more}")
        if self.unresolved:
            ex = ", ".join(sorted(self.unresolved)[:6])
            more = "" if len(self.unresolved) <= 6 else \
                f", and {len(self.unresolved) - 6} more"
            lines.append(
                f"WARNING: {len(self.unresolved)} gene symbol(s) are absent "
                f"from the transcript table even after checking HGNC symbol "
                f"history: {ex}{more}.")
            lines.append(
                "  Their abundance is unknown, so expression_weight and "
                "blind_spot_score are left empty and those rows are not "
                "ranked. They are written at the end of the output.")
        return lines
