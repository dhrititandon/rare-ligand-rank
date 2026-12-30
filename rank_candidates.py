#!/usr/bin/env python3
"""Rank any table of candidate peptides with rare-ligand-presence.

    python rank_candidates.py --input my_candidates.tsv --out-dir results

The input is one TSV or CSV. Only two columns are required:

    peptide        an 8-11mer of the 20 standard amino acids
    hla_allele     one or more alleles in MHCflurry nomenclature,
                   e.g. HLA-A*02:01, separated by ; or , or whitespace

Three columns are optional and change what the tool can do:

    sample_id      any grouping label. Rows are scored per group, so each
                   group is scored against its own alleles. Without it every
                   row is scored against the union of all alleles given,
                   which is wrong if your rows come from different people.
    gene           source gene symbol. Needed for the abundance term.
    tpm            abundance of that gene, any linear unit (TPM, FPKM, CPM).
                   Needs gene as well. Without it the abundance term is 1 for
                   every peptide and drops out of the ranking.

Column names are matched case-insensitively and common spellings are accepted
(peptide/sequence/mut_peptide, hla/allele/hla_allele, gene/gene_symbol,
tpm/fpkm/expression). Anything else in your file is carried through to the
output untouched.

The script scores every group twice, with the sequence CNN and without it, and
writes ranked tables plus a report of what it dropped and why.

Two rankings are written for each arm, because they answer different questions:

    ranked_blindspot.tsv   rl_blind_spot_score = p_bind x (1 - p_detect) x ew
                           MS detectability is PENALISED. Peptides that are
                           likely presented but that mass spectrometry is
                           likely to miss rise to the top. Use this to pick
                           targets that peptidomics would not have found.

    ranked_presence.tsv    rl_presence_score   = p_bind x ew
                           MS detectability is IGNORED. This is the model's
                           ranking for "most likely to be on the cell at all",
                           whether or not a mass spectrometer would see it.
                           Use this when you want the best candidates
                           full stop, including the easily detected ones.

The two differ only by the (1 - p_detect) factor, so a peptide near the top of
one and the bottom of the other is one whose rank is being driven by predicted
detectability rather than by binding or abundance. ranked.tsv is also written
as a copy of the blind-spot ranking, for anything downstream that expects the
old name.
"""
from __future__ import annotations

import argparse
import csv
import os
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
TOOL = os.path.join(HERE, "tool", "__main__.py")
AA = set("ACDEFGHIKLMNPQRSTVWY")

ALIASES = {
    "peptide": ["peptide", "sequence", "seq", "mut_peptide", "mutant peptide",
                "mutant_peptide", "mt_epitope_sequence", "epitope", "mt epitope sequence"],
    "hla_allele": ["hla_allele", "hla", "allele", "alleles", "mhc", "mhc_allele",
                   "hla_alleles", "restriction"],
    "patient": ["sample_id", "patient", "sample", "patient_id", "id", "subject", "case"],
    "gene": ["gene", "gene_symbol", "genesymbol", "symbol", "hugo", "hugo_symbol"],
    "tpm": ["tpm", "fpkm", "cpm", "expression", "gene_expression", "abundance", "rpkm"],
    "n_flank": ["n_flank", "nflank", "n_terminal_flank", "upstream"],
    "c_flank": ["c_flank", "cflank", "c_terminal_flank", "downstream"],
    "origin": ["origin", "class", "candidate_class", "source_class"],
}


def core_families(ranked_peptides, min_overlap=8):
    """Group a ranking into core families. Reporting only, never filtering.

    A shortlist of N peptides is not N hypotheses: tiling a protein, or
    walking a fusion breakpoint, yields length variants and shifted windows of
    the same stretch of sequence. Two peptides are in the same family when
    they share a contiguous window of `min_overlap` residues, 8 being the
    shortest class-I ligand.

    Grouping is greedy from the top of the ranking: each peptide joins the
    first family head it overlaps, or opens a family of its own. Connected
    components would be wrong here — input tiled at step 1 has every 9-mer
    sharing 8 residues with its neighbour, so single linkage chains a whole
    protein into one family and ends up counting genes rather than cores.

    Returns {peptide: head peptide}.
    """
    heads: list[str] = []
    index: dict[str, list[int]] = {}      # window -> heads carrying it
    assign: dict[str, str] = {}
    for p in ranked_peptides:
        if p in assign:
            continue
        ws = {p[i:i + min_overlap] for i in range(len(p) - min_overlap + 1)} \
            if len(p) >= min_overlap else set()
        hit = None
        for w in ws:
            for h in index.get(w, ()):
                if hit is None or h < hit:
                    hit = h               # earliest head ranked highest
        if hit is None:
            heads.append(p)
            for w in ws:
                index.setdefault(w, []).append(len(heads) - 1)
            assign[p] = p
        else:
            assign[p] = heads[hit]
    return assign


def percentiles(values):
    """Rank-normalise to 0-1 within this run, highest value -> 1.

    Used only by --binding-term composite. A raw affinity probability and a
    raw cleavage score are on different scales, so the only honest way to put
    them in one weighted sum is to rank each against the other candidates in
    the same run. That makes the result a statement about your own candidate
    list, not an absolute one. Ties share a rank, and None stays None.
    """
    idx = [i for i, v in enumerate(values) if v is not None]
    out = [None] * len(values)
    if not idx:
        return out
    order = sorted(idx, key=lambda i: values[i])
    n = len(order)
    i = 0
    while i < n:
        j = i
        while j + 1 < n and values[order[j + 1]] == values[order[i]]:
            j += 1
        p = 0.5 if n == 1 else ((i + j) / 2) / (n - 1)
        for k in range(i, j + 1):
            out[order[k]] = round(p, 5)
        i = j + 1
    return out


def sniff(path):
    with open(path, newline="", encoding="utf-8-sig") as fh:
        head = fh.read(8192)
    if "\t" in head.split("\n")[0]:
        return "\t"
    return "," if "," in head.split("\n")[0] else "\t"


def map_columns(fieldnames):
    got, used = {}, set()
    low = {f.strip().lower(): f for f in fieldnames if f}
    for canon, names in ALIASES.items():
        for n in names:
            if n in low and low[n] not in used:
                got[canon] = low[n]
                used.add(low[n])
                break
    return got


def normalise_allele(a: str) -> str:
    a = a.strip().replace(" ", "")
    if not a:
        return ""
    if not a.upper().startswith("HLA-"):
        a = "HLA-" + a
    a = "HLA-" + a[4:]
    # A0201 -> A*02:01 ; A02:01 -> A*02:01
    body = a[4:]
    if "*" not in body and len(body) >= 5 and body[0].isalpha():
        locus, rest = body[0], body[1:].replace(":", "")
        if rest.isdigit() and len(rest) >= 4:
            body = f"{locus}*{rest[:2]}:{rest[2:]}"
        elif ":" in body[1:]:
            body = f"{locus}*{body[1:]}"
    if "*" in body and ":" not in body:
        locus, rest = body.split("*", 1)
        if rest.isdigit() and len(rest) >= 4:
            body = f"{locus}*{rest[:2]}:{rest[2:]}"
    return "HLA-" + body


def split_alleles(cell: str):
    out = []
    for part in str(cell).replace(";", ",").replace("|", ",").replace("/", ",").split(","):
        for p in part.split():
            n = normalise_allele(p)
            if n and n != "HLA-":
                out.append(n)
    seen, uniq = set(), []
    for a in out:
        if a not in seen:
            seen.add(a)
            uniq.append(a)
    return uniq


def abundance_key(gene: str, junction: str) -> str:
    """The key the abundance map is built on for one candidate row.

    That map keeps the larger value when two rows share a key, so the key has
    to be as fine-grained as the abundance is. A gene symbol is right for most
    classes. It is wrong for fusions: two junctions of one gene pair both read
    `GENE1--GENE2`, they encode different peptides, and their abundances can
    differ by orders of magnitude, so keying on the symbol gives every
    junction of the pair the largest one's weight. Fold the junction in when
    the row names one.

    The row's own `gene` column is untouched, so output and display are
    unchanged; only what the weight is looked up under changes.

    >>> abundance_key("MYB--NFIB", "chr6:135517140|chr9:14088325")
    'MYB--NFIB|chr6:135517140|chr9:14088325'
    >>> abundance_key("TP53", "")
    'TP53'
    >>> abundance_key("", "chr1:1|chr2:2")
    ''
    >>> abundance_key("A--B|chr1:1|chr2:2", "chr1:1|chr2:2")
    'A--B|chr1:1|chr2:2'
    """
    g = (gene or "").strip()
    jn = str(junction or "").strip()
    if not g or not jn or jn in g:
        return g
    return f"{g}|{jn}"


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--input", required=True, help="your candidate table, TSV or CSV")
    ap.add_argument("--out-dir", default="results")
    ap.add_argument("--rank-on", default="blind_spot_score",
                    help="leave at the default to get both rankings "
                         "(blind_spot_score, which penalises MS "
                         "detectability, and presence_score, which does "
                         "not). Give any other column the tool emits to "
                         "write a single ranked_custom.tsv on that column "
                         "instead.")
    ap.add_argument("--ensemble-only", action="store_true",
                    help="skip the --no-seqnet arm")
    ap.add_argument("--binding-term", default="presentation",
                    choices=["p_bind", "presentation", "composite"],
                    help="what stands for 'can be presented' in both "
                         "rankings. p_bind is affinity alone. presentation "
                         "(default) is MHCflurry's presentation score, which "
                         "already folds affinity and C-terminal cleavage "
                         "together. composite is an explicit weighted sum of "
                         "rank-normalised affinity and cleavage, for when you "
                         "want to set that balance yourself.")
    ap.add_argument("--weights", default="0.77,0.23",
                    help="MHC and cleavage weights for --binding-term "
                         "composite (default 0.77,0.23, which is NetCTLpan's "
                         "own ratio with its TAP weight removed)")
    ap.add_argument("--top", type=int, default=50,
                    help="how many rows to write into each top-N table "
                         "(default 50). The full ranking is written too.")
    ap.add_argument("--expression-cap", default="none",
                    help="TPM at which the abundance term saturates. "
                         "Default 'none': the whole range is kept, normalised "
                         "by --expression-denominator. Give a positive "
                         "number (the tool's own default is 100) to reinstate "
                         "a ceiling, which makes every gene above it rank "
                         "alike.")
    ap.add_argument("--expression-denominator", default="",
                    help="with --expression-cap none, the TPM that "
                         "normalises the abundance term. Give a NUMBER to fix "
                         "it, which is what makes the column comparable "
                         "between runs. Left empty it is the highest TPM in "
                         "your input file, which is stable for that file but "
                         "not across files.")
    ap.add_argument("--cleavage-source", default="mhcflurry",
                    choices=["mhcflurry", "netcleave"],
                    help="which C-terminal cleavage score the composite term "
                         "uses. netcleave reads a proc_netcleave column, "
                         "which annotate_processing.py writes; rows it could "
                         "not score are left out of the term rather than "
                         "given a default.")
    ap.add_argument("--honour-cterm-constraint", action="store_true",
                    help="respect a cterm_constraint_applies column. Where it "
                         "is 0, the peptide comes from a signal peptide and "
                         "can reach MHC without the proteasome, so the "
                         "cleavage term is not evidence about it and is "
                         "dropped for that row instead of penalising it.")
    ap.add_argument("--missing-term", default="median",
                    choices=["median", "drop"],
                    help="what to do with a component that does not apply to "
                         "a row, i.e. the cleavage term for a signal-peptide "
                         "peptide. median (default) substitutes 0.5, the "
                         "uninformative middle of a percentile, so the row "
                         "keeps the same variance as every other. drop "
                         "renormalises over the remaining terms, which lets "
                         "the row keep its raw affinity rank and so pushes it "
                         "toward both extremes, over-representing those rows "
                         "at the top of the list.")
    ap.add_argument("--no-flanks", action="store_true",
                    help="ignore n_flank/c_flank columns even when present")
    a = ap.parse_args()

    os.makedirs(a.out_dir, exist_ok=True)
    delim = sniff(a.input)
    with open(a.input, newline="", encoding="utf-8-sig") as fh:
        rows = list(csv.DictReader(fh, delimiter=delim))
    if not rows:
        sys.exit("input has no data rows")
    cols = map_columns(rows[0].keys())
    for need in ("peptide", "hla_allele"):
        if need not in cols:
            sys.exit(f"could not find a '{need}' column. Columns seen: "
                     f"{list(rows[0].keys())}. See the header of this script.")
    print(f"columns used: {cols}", file=sys.stderr)
    if "patient" not in cols:
        print("NOTE: no sample_id column. Every peptide will be scored "
              "against the union of all alleles in the file. If your rows come "
              "from different samples, add a sample_id column.", file=sys.stderr)
    if "gene" not in cols or "tpm" not in cols:
        print("NOTE: no gene+tpm pair, so the abundance term is 1 for every "
              "peptide and contributes nothing to the ranking.", file=sys.stderr)

    dropped = []
    groups = {}
    for i, r in enumerate(rows, 2):
        pep = str(r.get(cols["peptide"], "")).strip().upper()
        if not pep:
            dropped.append((i, pep, "no peptide")); continue
        if not 8 <= len(pep) <= 11:
            dropped.append((i, pep, f"length {len(pep)}, outside 8-11")); continue
        if set(pep) - AA:
            dropped.append((i, pep, "non-standard residue " +
                            "".join(sorted(set(pep) - AA)))); continue
        al = split_alleles(r.get(cols["hla_allele"], ""))
        if not al:
            dropped.append((i, pep, "no usable allele")); continue
        g = str(r.get(cols["gene"], "")).strip() if "gene" in cols else ""
        tpm = None
        if "tpm" in cols:
            try:
                tpm = float(str(r.get(cols["tpm"], "")).strip())
            except ValueError:
                tpm = None
        key = str(r.get(cols["patient"], "ALL")).strip() if "patient" in cols else "ALL"
        nf = str(r.get(cols["n_flank"], "")).strip().upper() if "n_flank" in cols else ""
        cf = str(r.get(cols["c_flank"], "")).strip().upper() if "c_flank" in cols else ""
        akey = abundance_key(g, r.get("junction", ""))
        groups.setdefault(key, []).append({"row": i, "peptide": pep, "alleles": al,
                                           "gene": g, "abundance_key": akey,
                                           "tpm": tpm, "orig": r,
                                           "n_flank": nf, "c_flank": cf})
    print(f"{sum(len(v) for v in groups.values()):,} usable candidates in "
          f"{len(groups)} group(s); {len(dropped)} dropped", file=sys.stderr)

    # One denominator for the whole file, not one per patient group. Each
    # group is scored in its own tool run with its own small expression
    # table, so leaving the tool to take its own table maximum would give the
    # same gene a different weight in each patient. Fixing it here keeps
    # expression_weight meaning one thing across every group in the run.
    denominator = None
    cap_spec = str(a.expression_cap).strip().lower()
    if cap_spec not in ("none", "off"):
        # Validate here rather than letting the subprocess fail with a
        # traceback. A literal 0 is a plausible typo for "no cap" and means
        # the exact opposite, so it is refused rather than guessed at.
        try:
            if float(cap_spec) <= 0:
                sys.exit("--expression-cap must be a positive number, or "
                         "'none' for no ceiling. A cap of 0 would put every "
                         "peptide's abundance weight at 0.")
        except ValueError:
            sys.exit(f"--expression-cap must be a number or 'none', not "
                     f"{a.expression_cap!r}")
    if cap_spec in ("none", "off"):
        if a.expression_denominator.strip():
            try:
                denominator = float(a.expression_denominator)
            except ValueError:
                sys.exit("--expression-denominator must be a number")
            print(f"abundance normalised by {denominator:,.1f} TPM, fixed",
                  file=sys.stderr)
        else:
            seen_tpm = [it["tpm"] for v in groups.values() for it in v
                        if it["tpm"] is not None]
            denominator = max(seen_tpm) if seen_tpm else None
            if denominator:
                print(f"abundance normalised by {denominator:,.1f} TPM, the "
                      f"highest in {a.input}. Pass "
                      f"--expression-denominator to fix it if you will "
                      f"compare this run against another.", file=sys.stderr)

    arms = [("", False)] if a.ensemble_only else [("", False), ("_noseqnet", True)]
    results = {}
    for suffix, no_seqnet in arms:
        allrows = []
        for key, items in sorted(groups.items()):
            with tempfile.TemporaryDirectory() as td:
                pf = os.path.join(td, "peptides.txt")
                with open(pf, "w") as fh:
                    for it in items:
                        fh.write(it["peptide"] + "\n")
                alleles = sorted({x for it in items for x in it["alleles"]})
                af = os.path.join(td, "alleles.txt")
                with open(af, "w") as fh:
                    fh.write("\n".join(alleles) + "\n")
                cmd = [sys.executable, TOOL, "--peptides", pf, "--alleles", af,
                       "--out", os.path.join(td, "scored.tsv")]
                have_expr = any(it["abundance_key"] and it["tpm"] is not None
                                for it in items)
                if have_expr:
                    gm = os.path.join(td, "gene_map.tsv")
                    with open(gm, "w") as fh:
                        fh.write("peptide\tgene_symbol\n")
                        for it in items:
                            if it["abundance_key"]:
                                fh.write(f"{it['peptide']}\t"
                                         f"{it['abundance_key']}\n")
                    ex = os.path.join(td, "expr.tsv")
                    seen = {}
                    for it in items:
                        if it["abundance_key"] and it["tpm"] is not None:
                            seen[it["abundance_key"]] = max(
                                seen.get(it["abundance_key"], 0.0), it["tpm"])
                    with open(ex, "w") as fh:
                        fh.write("gene_symbol\ttpm\n")
                        for g, v in sorted(seen.items()):
                            fh.write(f"{g}\t{v}\n")
                    cmd += ["--gene-map", gm, "--transcripts", ex]
                have_fl = (not a.no_flanks and
                           any(it["n_flank"] or it["c_flank"] for it in items))
                if have_fl:
                    ff = os.path.join(td, "flanks.tsv")
                    best = {}
                    for it in items:
                        # one peptide can come from several ORFs with
                        # different context. Keep the first; a peptide whose
                        # cleavage verdict depends on which copy you pick is
                        # flagged in the report rather than averaged.
                        best.setdefault(it["peptide"],
                                        (it["n_flank"], it["c_flank"]))
                    with open(ff, "w") as fh:
                        fh.write("peptide\tn_flank\tc_flank\n")
                        for pep2, (nf2, cf2) in sorted(best.items()):
                            fh.write(f"{pep2}\t{nf2}\t{cf2}\n")
                    cmd += ["--flanks", ff]
                cmd += ["--expression-cap", str(a.expression_cap)]
                if denominator is not None:
                    cmd += ["--expression-denominator", repr(denominator)]
                if no_seqnet:
                    cmd.append("--no-seqnet")
                print(f"  [{key}] {len(items)} peptides, {len(alleles)} alleles"
                      f"{' (+abundance)' if have_expr else ''}"
                      f"{' (+flanks)' if have_fl else ''}"
                      f"{' [--no-seqnet]' if no_seqnet else ''}", file=sys.stderr)
                subprocess.run(cmd, check=True)
                scored = {r["peptide"]: r for r in
                          csv.DictReader(open(os.path.join(td, "scored.tsv")),
                                         delimiter="\t")}
            for it in items:
                s = scored.get(it["peptide"])
                if s is None:
                    dropped.append((it["row"], it["peptide"], "tool returned no row"))
                    continue
                out = dict(it["orig"])
                out["group"] = key
                for k, v in s.items():
                    if k != "peptide":
                        out["rl_" + k] = v
                out["peptide"] = it["peptide"]
                out["n_flank"] = it["n_flank"]
                out["c_flank"] = it["c_flank"]
                out["origin"] = (str(it["orig"].get(cols["origin"], "")).strip()
                                 if "origin" in cols else "")
                allrows.append(out)
        # ---- the term that stands for "can be presented at all" ----------
        def f(r, k, default=None):
            try:
                return float(r.get("rl_" + k, ""))
            except (TypeError, ValueError):
                return default

        # Antigen-generation columns, if the table carries them. A row whose
        # cterm_constraint_applies is 0 is from a signal peptide and reaches
        # MHC by a proteasome-free route, so a low cleavage score says
        # nothing about it. Dropping the term for that row is not the same as
        # giving it a good score: the composite renormalises over the terms
        # it does have, and `presentation` falls back to affinity alone,
        # which is recorded per row in term_source.
        def constraint_off(r):
            if not a.honour_cterm_constraint:
                return False
            v = str(r.get("cterm_constraint_applies",
                          r.get("rl_cterm_constraint_applies", ""))).strip()
            return v == "0"
        n_off = sum(1 for r in allrows if constraint_off(r))
        if a.honour_cterm_constraint:
            print(f"  {n_off:,} of {len(allrows):,} rows are from a signal "
                  f"peptide; the cleavage term is dropped for them, not "
                  f"relaxed", file=sys.stderr)

        def cleavage_of(r):
            if constraint_off(r):
                return None
            if a.cleavage_source == "netcleave":
                try:
                    return float(str(r.get("proc_netcleave", "")).strip())
                except (TypeError, ValueError):
                    return None
            return f(r, "processing_score")

        if a.binding_term == "composite":
            wm, wc = [float(x) for x in a.weights.split(",")]
            # each component is rank-normalised within this run before the
            # weighted sum, because a raw affinity probability and a raw
            # cleavage score are not on a comparable scale. That also makes
            # the result a statement about this candidate list rather than an
            # absolute one, which is why it is not the default.
            mhc = percentiles([f(r, "p_bind") for r in allrows])
            clv = percentiles([cleavage_of(r) for r in allrows])
            for r, m_, c_ in zip(allrows, mhc, clv):
                # A component that does not apply is not the same as a
                # component that scores badly, but nor is it a free pass.
                # Substituting the uninformative middle keeps the row's
                # variance comparable to the rest; renormalising over the
                # remaining terms does not, because the row then carries its
                # raw affinity rank straight through and lands nearer the
                # extremes than any blended row can.
                imputed = False
                if c_ is None and a.missing_term == "median" and m_ is not None:
                    c_, imputed = 0.5, True
                parts, wsum = 0.0, 0.0
                for w, v in ((wm, m_), (wc, c_)):
                    if w and v is not None:
                        parts += w * v
                        wsum += w
                r["score_term"] = round(parts / wsum, 5) if wsum else ""
                r["term_source"] = ("affinity_only" if c_ is None else
                                    "affinity+median_cleavage" if imputed else
                                    f"affinity+{a.cleavage_source}")
        else:
            key = ("p_bind" if a.binding_term == "p_bind"
                   else "presentation_score")
            for r in allrows:
                # presentation_score has cleavage baked in by MHCflurry and
                # cannot be unbaked, so a signal-peptide row falls back to
                # affinity alone rather than carrying a penalty that does not
                # apply to it.
                if key == "presentation_score" and constraint_off(r):
                    v, src = f(r, "p_bind"), "affinity_only"
                else:
                    v, src = f(r, key), ("affinity_only" if key == "p_bind"
                                         else "mhcflurry_presentation")
                r["score_term"] = "" if v is None else round(v, 5)
                r["term_source"] = src

        # ---- the two rankings --------------------------------------------
        for r in allrows:
            term = r["score_term"]
            ew = f(r, "expression_weight")
            pdet = f(r, "p_detect")
            if term == "" or ew is None:
                r["score_presence"] = r["score_blindspot"] = ""
                continue
            r["score_presence"] = round(float(term) * ew, 5)
            r["score_blindspot"] = ("" if pdet is None else
                                    round(float(term) * (1 - pdet) * ew, 5))

        modes = [("blindspot", "score_blindspot"), ("presence", "score_presence")]
        if a.rank_on not in ("blind_spot_score", "presence_score"):
            modes = [("custom", "rl_" + a.rank_on)]

        for name, col in modes:
            if allrows and col not in allrows[0]:
                sys.exit(f"{col} is not a column available for ranking. "
                         f"Available: {sorted(allrows[0])}")

            def key_fn(r, _c=col):
                v = r.get(_c, "")
                try:
                    return -float(v)
                except (TypeError, ValueError):
                    return float("inf")   # unranked rows last
            unranked = sum(1 for r in allrows if key_fn(r) == float("inf"))
            ordered = sorted(allrows, key=key_fn)
            fields = ["rank"] + [c for c in ordered[0]]

            def write(path, subset):
                with open(path, "w", newline="") as fh:
                    w = csv.DictWriter(fh, delimiter="\t", fieldnames=fields,
                                       extrasaction="ignore", lineterminator="\n")
                    w.writeheader()
                    for i, r in enumerate(subset, 1):
                        w.writerow({"rank": i, **r})

            write(os.path.join(a.out_dir, f"ranked_{name}{suffix}.tsv"), ordered)
            if name == "blindspot":
                write(os.path.join(a.out_dir, f"ranked{suffix}.tsv"), ordered)

            # top-N tables, overall and one per candidate class. The class
            # split exists because a novel junction and a de novo intergenic
            # ORF are not competing for the same slot on a panel: one of them
            # is a splice variant of a real protein and the other is a
            # hypothesis about an unannotated one, and a single list buries
            # whichever class scores lower on average.
            if a.top:
                ranked_only = [r for r in ordered if key_fn(r) != float("inf")]
                write(os.path.join(a.out_dir, f"top{a.top}_{name}{suffix}.tsv"),
                      ranked_only[:a.top])
                classes = [c for c in dict.fromkeys(r.get("origin", "")
                                                    for r in ranked_only) if c]
                for cls in classes:
                    sub = [r for r in ranked_only if r.get("origin") == cls][:a.top]
                    write(os.path.join(a.out_dir,
                                       f"top{a.top}_{name}_{cls}{suffix}.tsv"), sub)
                if classes:
                    print(f"  top-{a.top} tables written for: overall, "
                          f"{', '.join(classes)}", file=sys.stderr)

            if unranked:
                print(f"  {unranked} rows had no {col} (abundance unknown for "
                      f"their gene) and are listed last, unranked",
                      file=sys.stderr)
            print(f"wrote ranked_{name}{suffix}.tsv ({len(ordered):,} rows)",
                  file=sys.stderr)
            results[name + suffix] = ordered


    rep = os.path.join(a.out_dir, "run_report.txt")
    with open(rep, "w") as fh:
        fh.write(f"input: {a.input}\ncolumns used: {cols}\n")
        fh.write(f"groups: {len(groups)}\n")
        for k, v in sorted(groups.items()):
            fh.write(f"  {k}: {len(v)} candidates, "
                     f"{len(sorted({x for it in v for x in it['alleles']}))} alleles\n")
        fh.write(f"binding term: {a.binding_term}\n")
        fh.write(f"flanks used: {'n_flank' in cols and not a.no_flanks}\n")
        fh.write(f"abundance cap: {a.expression_cap}\n")
        fh.write(f"cleavage source: {a.cleavage_source}\n")
        fh.write(f"cterm constraint honoured: {a.honour_cterm_constraint}\n")
        fh.write(f"inapplicable terms: {a.missing_term}\n")
        fh.write(f"abundance denominator: "
                 f"{denominator if denominator is not None else 'n/a'}\n")
        if a.binding_term == "composite":
            fh.write(f"composite weights (MHC, cleavage): {a.weights}\n")
        if "blindspot" in results and "presence" in results:
            b = {r["peptide"]: i for i, r in enumerate(results["blindspot"])}
            pr = {r["peptide"]: i for i, r in enumerate(results["presence"])}
            both = [p for p in b if p in pr]
            if both:
                n = len(both)
                flip = sum(1 for p in both if abs(b[p] - pr[p]) > 0.25 * n)
                fh.write("\nblind-spot vs presence ranking (ensemble arm):\n")
                fh.write(f"  {n} peptides in both\n")
                fh.write(f"  {flip} move by more than a quarter of the list "
                         f"between them; those are the ones whose position is "
                         f"driven by predicted MS detectability\n")
                topb = {r["peptide"] for r in results["blindspot"][:max(1, n // 10)]}
                topp = {r["peptide"] for r in results["presence"][:max(1, n // 10)]}
                fh.write(f"  top decile overlap: {len(topb & topp)} of "
                         f"{len(topb)}\n")
        # How many distinct cores the panel actually covers. A count, not a
        # filter: nothing is dropped and no score changes. On a tiled run this
        # is usually near the panel size, which is itself worth knowing — it
        # says the ranking is not spending slots twice. On a fusion run it can
        # be far lower, because a breakpoint has only a few cores to offer.
        if "blindspot" in results:
            ranked_peps = [r["peptide"] for r in results["blindspot"]
                           if r.get("peptide")]
            if ranked_peps:
                fam = core_families(ranked_peps)
                sizes = {}
                for p in ranked_peps:
                    sizes[fam[p]] = sizes.get(fam[p], 0) + 1
                biggest = max(sizes.items(), key=lambda kv: kv[1])
                fh.write("\ncore families (shared 8-residue window):\n")
                fh.write(f"  {len(ranked_peps):,} ranked peptides cover "
                         f"{len(sizes):,} distinct cores\n")
                fh.write(f"  largest family: {biggest[1]} peptides, headed by "
                         f"{biggest[0]}\n")
                if a.top:
                    head = ranked_peps[:a.top]
                    fh.write(f"  top {a.top}: {len({fam[p] for p in head})} "
                             f"distinct cores of {len(head)} peptides\n")
                fh.write("  A family is one hypothesis. Within a family the "
                         "ranking picks a length variant, and that choice is "
                         "not validated — order the family, not just its "
                         "head, where it matters.\n")
        fh.write(f"dropped rows: {len(dropped)}\n")
        for row, pep, why in dropped:
            fh.write(f"  line {row}: {pep or '(blank)'} — {why}\n")
        if "blindspot_noseqnet" in results:
            e = {r["peptide"]: i for i, r in enumerate(results["blindspot"])}
            l = {r["peptide"]: i for i, r in enumerate(results["blindspot_noseqnet"])}
            both = [p for p in e if p in l]
            moved = sum(1 for p in both if e[p] != l[p])
            big = sum(1 for p in both if abs(e[p] - l[p]) > 0.1 * len(both))
            fh.write(f"\nensemble vs logistic-alone ranking:\n")
            fh.write(f"  {moved} of {len(both)} peptides change rank at all\n")
            fh.write(f"  {big} move by more than a tenth of the list\n")
    print(f"wrote {rep}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
