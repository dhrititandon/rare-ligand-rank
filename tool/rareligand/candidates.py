"""Turn a transcript table into a candidate peptide list.

Transcript-only mode: take the most abundant genes, pull their protein
sequences out of a proteome FASTA, and tile every k-mer. Tiling is linear in
protein length, so the gene cap is what keeps the run finite; see
``estimate_peptides``.
"""
from __future__ import annotations

import csv
import gzip
import re
import sys
from typing import Iterable

AA = set("ACDEFGHIKLMNPQRSTVWY")


def read_expression(path: str) -> dict[str, float]:
    """TSV with headers gene_symbol and tpm. Keeps the max per symbol."""
    tpm: dict[str, float] = {}
    with open(path) as fh:
        rdr = csv.DictReader(fh, delimiter="\t")
        if not rdr.fieldnames or "gene_symbol" not in rdr.fieldnames or "tpm" not in rdr.fieldnames:
            sys.exit(f"{path}: needs tab-separated columns 'gene_symbol' and 'tpm'")
        for row in rdr:
            try:
                v = float(row["tpm"])
            except (TypeError, ValueError):
                continue
            g = (row["gene_symbol"] or "").strip()
            if g:
                tpm[g] = max(v, tpm.get(g, 0.0))
    return tpm


def read_proteome(path: str) -> dict[str, str]:
    """UniProt-style FASTA -> {gene_symbol: longest sequence}."""
    opener = gzip.open if path.endswith(".gz") else open
    by_gene: dict[str, str] = {}
    gene, chunks = None, []

    def flush():
        if gene and chunks:
            seq = "".join(chunks)
            if len(seq) > len(by_gene.get(gene, "")):
                by_gene[gene] = seq

    with opener(path, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                flush()
                m = re.search(r"\bGN=([^\s]+)", line)
                gene = m.group(1) if m else None
                chunks = []
            elif gene:
                chunks.append(line.strip())
    flush()
    return by_gene


def estimate_peptides(proteins: Iterable[str], lengths: Iterable[int]) -> int:
    lengths = list(lengths)
    return sum(max(0, len(p) - L + 1) for p in proteins for L in lengths)


def tile(seq: str, lengths: Iterable[int]) -> set[str]:
    out = set()
    for L in lengths:
        for i in range(len(seq) - L + 1):
            frag = seq[i:i + L]
            if AA.issuperset(frag):
                out.add(frag)
    return out


def build(expression: str, proteome: str, lengths: Iterable[int],
          top_genes: int, min_tpm: float = 1.0):
    """Return (peptides, peptide->gene, gene->tpm) for the top expressed genes."""
    tpm = read_expression(expression)
    prot = read_proteome(proteome)
    ranked = [(g, v) for g, v in sorted(tpm.items(), key=lambda kv: -kv[1])
              if v >= min_tpm and g in prot]
    if not ranked:
        sys.exit("no gene in the expression table matched the proteome "
                 "(check that both use gene symbols)")
    chosen = ranked[:top_genes]
    lengths = list(lengths)
    n_est = estimate_peptides([prot[g] for g, _ in chosen], lengths)
    print(f"  {len(tpm):,} genes in expression table, {len(prot):,} in proteome, "
          f"{len(ranked):,} usable", file=sys.stderr)
    print(f"  tiling the top {len(chosen):,} by TPM at lengths {lengths} "
          f"-> about {n_est:,} peptides before deduplication", file=sys.stderr)

    pep2gene: dict[str, str] = {}
    gene_tpm: dict[str, float] = {}
    for g, v in chosen:
        gene_tpm[g] = v
        for frag in tile(prot[g], lengths):
            # a fragment shared by two genes is credited to the more abundant,
            # which is the one that would dominate its supply
            if frag not in pep2gene or v > gene_tpm.get(pep2gene[frag], 0.0):
                pep2gene[frag] = g
    peptides = sorted(pep2gene)
    print(f"  {len(peptides):,} unique candidate peptides", file=sys.stderr)
    return peptides, pep2gene, gene_tpm
