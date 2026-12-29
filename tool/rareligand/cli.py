"""Command line entry point.

Three input modes. An MHC allele list is required in all of them.

  1. transcripts only        --transcripts expr.tsv --proteome human.fasta.gz
  2. transcripts + peptidome  ... --peptidome seen.txt
  3. a peptide list           --peptides candidates.txt
"""
from __future__ import annotations

import argparse
import csv
import sys

from . import candidates as cand
from . import score as sc
from .detectability import DetectabilityModel
from .genes import GeneResolver

LIMITS = """
What this ranking is, and is not
  Composition predicts MS recovery of presented peptides. A 69-feature
  logistic model and a sequence CNN are combined as the mean of their logits:
      5-fold out-of-fold AUC [withheld] (95% CI [withheld]-[withheld]), n = 3,462
      logistic alone, same folds: [withheld]
  That transfers to independent material:
      held-out melanoma elution AUC [withheld] (95% CI [withheld]-[withheld]), n = 623
      logistic alone, same peptides: [withheld]; the gain is
      [withheld] (95% CI [withheld] to [withheld]) by paired bootstrap
  It does NOT predict immunogenicity:
      AUC [withheld] (95% CI [withheld]-[withheld]) - the interval crosses chance
  blind_spot_score is a triage ranking for ordering a synthesis panel,
  not a calibrated probability and not an immunogenicity call.
"""


def parse_args(argv=None):
    p = argparse.ArgumentParser(
        prog="rare-ligand-presence",
        description="Rank peptides likely presented on HLA but invisible to "
                    "standard immunopeptidomics.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=LIMITS)

    p.add_argument("--alleles", required=True,
                   help="REQUIRED. Comma-separated, MHCflurry nomenclature, "
                        "e.g. \"HLA-A*02:01,HLA-A*03:01,HLA-B*07:02\". "
                        "Or a file with one allele per line.")

    src = p.add_argument_group("candidate source (pick one)")
    src.add_argument("--peptides", help="file of 8-11mers, one per line")
    src.add_argument("--transcripts",
                     help="TSV with columns gene_symbol and tpm")
    src.add_argument("--proteome",
                     help="protein FASTA (UniProt style, GN= in headers); "
                          "required with --transcripts")

    opt = p.add_argument_group("options")
    opt.add_argument("--peptidome",
                     help="peptides your own MS already recovered, one per "
                          "line. Marks them, and with --exclude-seen drops them")
    opt.add_argument("--exclude-seen", action="store_true",
                     help="drop peptides already in --peptidome")
    opt.add_argument("--expression-cap", default="100",
                     help="TPM at which the abundance term saturates "
                          "(default 100: a gene at or above it scores 1, so "
                          "100 and 5,000 TPM rank alike). Give 'none' to keep "
                          "the whole range, normalised by "
                          "--expression-denominator. 'none' changes the "
                          "ranking: above the old ceiling, abundance starts "
                          "counting again. It also adds an "
                          "expression_denominator column to the output")
    opt.add_argument("--expression-denominator", default="table-max",
                     help="with --expression-cap none, what normalises the "
                          "abundance term. A NUMBER fixes it. table-max "
                          "(default) is the highest TPM in --transcripts and "
                          "p999 its 99.9th percentile, which is less exposed "
                          "to one outlier gene. All three are properties of "
                          "the transcript table, never of the scored "
                          "peptides, so the column means the same thing in "
                          "every run against that table. Pass a number when "
                          "runs use different transcript tables and must "
                          "still be comparable")
    opt.add_argument("--flanks",
                     help="TSV with columns peptide, n_flank, c_flank: the "
                          "residues flanking each peptide in its source "
                          "protein or ORF. Optional. When BOTH flanks are "
                          "known, MHCflurry uses its with-flanks "
                          "antigen-processing model, so processing_score "
                          "reflects whether the peptide can actually be cut "
                          "out, not just whether it binds. A peptide with one "
                          "flank or neither is scored without flanks, because "
                          "an empty flank is not a neutral placeholder: it "
                          "inflates the score")
    opt.add_argument("--gene-map",
                     help="TSV with columns peptide and gene_symbol; only "
                          "needed with --peptides when you also pass "
                          "--transcripts for abundance")
    opt.add_argument("--lengths", default="9",
                     help="peptide lengths to tile, comma-separated "
                          "(default 9; 8,9,10,11 is the full class-I range)")
    opt.add_argument("--top-genes", type=int, default=200,
                     help="how many of the most abundant genes to tile "
                          "(default 200; runtime is roughly linear in this)")
    opt.add_argument("--min-tpm", type=float, default=1.0,
                     help="ignore genes below this TPM (default 1.0)")
    opt.add_argument("--model", help="override the bundled detectability model")
    opt.add_argument("--seqnet", help="override the bundled sequence CNN")
    opt.add_argument("--no-seqnet", action="store_true",
                     help="score with the 69-feature logistic model alone, "
                          "without the sequence CNN")
    opt.add_argument("--top", type=int, default=0,
                     help="write only the top N rows (default: all)")
    opt.add_argument("--out", default="scored_ligands.tsv")

    a = p.parse_args(argv)
    if not a.peptides and not a.transcripts:
        p.error("give either --peptides or --transcripts")
    # a proteome is only needed when transcripts are the candidate SOURCE;
    # with --peptides, --transcripts only supplies the abundance term
    if a.transcripts and not a.peptides and not a.proteome:
        p.error("--transcripts needs --proteome (see scripts/fetch_proteome.py)")
    return a


def read_alleles(spec: str) -> list[str]:
    import os
    if os.path.exists(spec):
        items = [l.strip() for l in open(spec) if l.strip()
                 and not l.startswith("#")]
    else:
        items = [x.strip() for x in spec.split(",") if x.strip()]
    if not items:
        sys.exit("no alleles given")
    return items


def score_with_flanks(peptides, alleles, path: str):
    """Score in two batches: peptides with full flanking context, and the rest.

    An empty flank is NOT the same input as no flank. MHCflurry selects a
    different antigen-processing model for the two, and an empty string only
    ever inflates `processing_score`, which feeds `ms_bias_gap`.

    BOTH flanks must be known to use the with-flanks model. There is no way to
    tell that predictor "this side is known and that side is not": a
    half-known peptide would be handed an empty string for the other side, and
    a half-known flank is inflated about as badly as an empty one, a
    C-terminal-only flank being barely better than an N-terminal-only one.
    Nothing is recovered by treating partial as partial, so a peptide at an
    ORF boundary goes down the no-flank path, which asks less of the model but
    asks it honestly. The measured table is in the README under guardrail 7,
    kept out of this file so a figure scan over the package stays readable.
    """
    fl = {}
    for row in csv.DictReader(open(path), delimiter="\t"):
        fl[row["peptide"].strip().upper()] = (
            (row.get("n_flank") or "").strip().upper(),
            (row.get("c_flank") or "").strip().upper())
    with_fl = [p for p in peptides if all(fl.get(p, ("", "")))]
    without = [p for p in peptides if not all(fl.get(p, ("", "")))]
    partial = sum(1 for p in peptides
                  if any(fl.get(p, ("", ""))) and not all(fl.get(p, ("", ""))))
    print(f"  {len(with_fl):,} peptides have flanking context on both sides, "
          f"{len(without):,} do not", file=sys.stderr)
    if partial:
        print(f"  {partial:,} of those have one flank only and are scored "
              f"without flanks: an empty flank is not a neutral placeholder, "
              f"it inflates the processing score", file=sys.stderr)
    parts = []
    if with_fl:
        parts.append(sc.run_mhcflurry(
            with_fl, alleles,
            n_flanks=[fl[p][0] for p in with_fl],
            c_flanks=[fl[p][1] for p in with_fl]))
    if without:
        parts.append(sc.run_mhcflurry(without, alleles))
    if len(parts) == 1:
        return parts[0]
    import pandas as pd
    return pd.concat(parts, ignore_index=True)


def resolve_denominator(spec: str, gene_tpm) -> tuple[float, str]:
    """The constant that normalises the uncapped abundance term.

    Deliberately never the maximum over the scored peptides. That would make
    `expression_weight` a property of which candidates happened to be in the
    batch, so the same gene would score differently in two runs and anyone
    diffing two panels would be reading an artefact.

    Note that taking it from the transcript table is only enough while every
    run sees the SAME table. A caller that scores one group at a time, each
    with its own subsetted table, reintroduces the problem one level up: pass
    an explicit number computed once over the whole input instead.
    """
    s = str(spec).strip().lower()
    vals = sorted(v for v in gene_tpm.values() if v is not None)
    if not vals:
        return 1.0, "no abundance data"
    if s in ("table-max", "max"):
        return vals[-1], "the highest TPM in the transcript table"
    if s in ("p999", "p99.9"):
        return vals[int(0.999 * (len(vals) - 1))], \
            "the 99.9th percentile of the transcript table"
    try:
        return float(s), "fixed on the command line"
    except ValueError:
        sys.exit(f"--expression-denominator must be a number, table-max or "
                 f"p999, not {spec!r}")


def read_peptide_list(path: str) -> list[str]:
    out: set[str] = set()
    skipped: list[str] = []
    for line in open(path):
        s = line.strip().upper()
        if not s or s.startswith("#"):
            continue
        if s.isalpha() and 8 <= len(s) <= 11 and cand.AA.issuperset(s):
            out.add(s)
        else:
            skipped.append(s)
    if skipped:
        # name them: a count alone reads as a rounding error, and the usual
        # cause is a selenocysteine (U) peptide that MHCflurry cannot score,
        # which is a real peptide the caller may want to know they have lost
        ex = ", ".join(skipped[:5])
        more = "" if len(skipped) <= 5 else f", and {len(skipped) - 5} more"
        print(f"  skipped {len(skipped):,} input line(s) that are not 8-11mers "
              f"of the 20 standard amino acids: {ex}{more}", file=sys.stderr)
    return sorted(out)


def main(argv=None) -> int:
    a = parse_args(argv)
    alleles = read_alleles(a.alleles)
    lengths = [int(x) for x in a.lengths.split(",") if x.strip()]
    if any(L < 8 or L > 11 for L in lengths):
        sys.exit("--lengths must be within 8-11, the range class-I MHC binds "
                 "and MHCflurry models")

    print(f"alleles: {', '.join(alleles)}", file=sys.stderr)

    pep2gene: dict[str, str] = {}
    gene_tpm: dict[str, float] = {}

    if a.peptides:
        # an explicit candidate list always wins; --transcripts then only
        # supplies the abundance term, via --gene-map
        print("candidate source: peptide list", file=sys.stderr)
        peptides = read_peptide_list(a.peptides)
        print(f"  {len(peptides):,} unique candidate peptides", file=sys.stderr)
        if a.gene_map:
            for row in csv.DictReader(open(a.gene_map), delimiter="\t"):
                pep2gene[row["peptide"].strip().upper()] = row["gene_symbol"]
        if a.transcripts:
            gene_tpm = cand.read_expression(a.transcripts)
            if not a.gene_map:
                print("  note: --transcripts without --gene-map cannot be "
                      "joined to a peptide list; the abundance term stays 1",
                      file=sys.stderr)
    else:
        print("candidate source: transcripts", file=sys.stderr)
        peptides, pep2gene, gene_tpm = cand.build(
            a.transcripts, a.proteome, lengths, a.top_genes, a.min_tpm)

    seen: set[str] = set()
    if a.peptidome:
        seen = set(read_peptide_list(a.peptidome))
        print(f"  {len(seen):,} peptides in your peptidome", file=sys.stderr)
        if a.exclude_seen:
            before = len(peptides)
            peptides = [p for p in peptides if p not in seen]
            print(f"  dropped {before - len(peptides):,} already recovered",
                  file=sys.stderr)

    if not peptides:
        sys.exit("no candidate peptides left to score")

    # NOTE: with --flanks this concatenates two predict() calls, so df row
    # order does not follow the input peptide order. Nothing below may assume
    # it does. `peps` is re-read from df immediately after, and every lookup
    # is keyed on the peptide, so the code is safe as written -- keep it that
    # way if you add anything that indexes into `peptides`.
    df = score_with_flanks(peptides, alleles, a.flanks) if a.flanks \
        else sc.run_mhcflurry(peptides, alleles)
    pctcol = sc.percentile_column(df)

    model = DetectabilityModel.load(a.model, use_seqnet=not a.no_seqnet,
                                    seqnet_path=a.seqnet)
    if not a.no_seqnet and model.seqnet is None:
        print("  note: the sequence CNN was not found; scoring with the "
              "logistic model alone", file=sys.stderr)
    print(f"  {model.provenance()}", file=sys.stderr)

    peps = list(df["peptide"])
    p_detect = model.p_detect(peps)
    have_expr = bool(gene_tpm)
    resolver = GeneResolver(gene_tpm) if have_expr else None

    cap_spec = str(a.expression_cap).strip().lower()
    uncapped = cap_spec in ("none", "off")
    cap_val = sc.EXPRESSION_CAP
    if not uncapped:
        try:
            cap_val = float(cap_spec)
        except ValueError:
            sys.exit(f"--expression-cap must be a number or 'none', not "
                     f"{a.expression_cap!r}")
        if cap_val <= 0:
            sys.exit("--expression-cap must be above 0; pass 'none' to "
                     "remove the ceiling")
    denom, how = (resolve_denominator(a.expression_denominator, gene_tpm)
                  if have_expr and uncapped else (1.0, ""))
    if have_expr and uncapped:
        print(f"  abundance uncapped, normalised by {denom:,.1f} TPM "
              f"({how})", file=sys.stderr)

    rows = []
    for i, pep in enumerate(peps):
        gene = pep2gene.get(pep, "")
        tpm = resolver.tpm(gene) if resolver else None
        pb = sc.p_bind_from_percentile(float(df[pctcol].iloc[i]))
        pd_ = p_detect[i]
        # no transcript table at all: the term drops out for every peptide
        # alike. A gene the table does not cover: unknown, and it stays
        # unknown rather than being given a number.
        if not have_expr:
            ew = 1.0
        elif uncapped:
            ew = sc.expression_weight_uncapped(tpm, denom)
        else:
            ew = sc.expression_weight(tpm, cap_val)
        aff = float(df["affinity"].iloc[i])
        proc = float(df["processing_score"].iloc[i])
        rows.append({
            "peptide": pep,
            "best_allele": df["best_allele"].iloc[i],
            "affinity_nM": round(aff, 2),
            "affinity_percentile": round(float(df[pctcol].iloc[i]), 4),
            "p_bind": round(pb, 4),
            "processing_score": round(proc, 4),
            "presentation_score": round(float(df["presentation_score"].iloc[i]), 4),
            "p_detect": round(pd_, 4),
            "gene": gene,
            "tpm": "" if tpm is None else round(tpm, 3),
            "expression_weight": "" if ew is None else round(ew, 4),
            "blind_spot_score": "" if ew is None
                                else round(pb * (1 - pd_) * ew, 5),
            "ms_bias_gap": round(pb - proc, 4),
            "tesla_gate": int(aff < 34 and (tpm is not None and tpm > 33)),
            "seen_in_peptidome": int(pep in seen),
        })
        if uncapped and have_expr:
            # An uncapped expression_weight is meaningless without the
            # constant it was divided by, so the constant travels with the
            # data rather than only in the log. Default runs keep the old
            # schema exactly, so nothing that reads the capped output breaks.
            rows[-1]["expression_denominator"] = round(denom, 3)

    # rows whose abundance is unknown carry no score, so they cannot be
    # ranked. They are kept, unranked, at the end of the file rather than
    # dropped, and --top applies to the ranked rows only.
    ranked = [r for r in rows if r["blind_spot_score"] != ""]
    unranked = [r for r in rows if r["blind_spot_score"] == ""]
    ranked.sort(key=lambda r: -r["blind_spot_score"])
    if a.top:
        ranked = ranked[:a.top]
    rows = ranked + unranked

    with open(a.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(rows)

    print(f"\nwrote {len(rows):,} rows to {a.out}", file=sys.stderr)
    if resolver:
        for line in resolver.report():
            print(line, file=sys.stderr)
        if unranked:
            print(f"  {len(unranked):,} of {len(rows):,} rows are unranked for "
                  f"want of abundance data.", file=sys.stderr)
    if not have_expr:
        # Do not say the abundance was never supplied: the usual cause is a
        # table that WAS supplied and then matched no candidate, and saying
        # otherwise sends the reader looking in the wrong place.
        print("NOTE: no candidate carried a usable abundance, so "
              "expression_weight is 1 for every peptide — the maximum, not "
              "zero — and the ranking is binding-only. If you did pass an "
              "abundance table, its identifiers did not match any candidate's "
              "gene or transcript; check the warnings from the generation "
              "step.", file=sys.stderr)
    if seen:
        novel = sum(1 for r in rows if not r["seen_in_peptidome"])
        print(f"{novel:,} of {len(rows):,} are not in your peptidome.",
              file=sys.stderr)
    print(LIMITS, file=sys.stderr)

    show = ["peptide", "best_allele", "affinity_nM", "p_bind", "p_detect",
            "tpm", "blind_spot_score", "ms_bias_gap"]
    print("top 10 by blind_spot_score", file=sys.stderr)
    print("\t".join(show), file=sys.stderr)
    for r in ranked[:10]:
        print("\t".join(str(r[c]) for c in show), file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
