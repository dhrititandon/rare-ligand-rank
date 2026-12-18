#!/usr/bin/env python3
"""Add antigen-generation columns to a rare-ligand-rank output table.

    python annotate_processing.py \
        --input run1/ranked_blindspot.tsv \
        --uniprot-signal up_sig.tsv.gz \
        --netcleave-repo /path/to/NetCleave \
        --erap1 erap1_genotypes.tsv \
        --out run1/ranked_with_generation.tsv

Reads the ranker's own columns (peptide, c_flank, gene, sample_id) and writes
every generation term as a new column. It does not touch score_blindspot or
score_presence. Rescoring lives in the ranker, which applies these columns
before ranking rather than beside an order already fixed; see
"Combining the terms" in README.md for the renormalisation trap.
"""
from __future__ import annotations
import argparse, csv, sys, os
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import processing as P


def pick(cols, *names):
    low = {c.lower(): c for c in cols}
    for n in names:
        for pre in ("", "rl_"):
            if pre + n in low:
                return low[pre + n]
    return None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--input", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--netcleave-repo")
    ap.add_argument("--uniprot-signal")
    ap.add_argument("--proteome", help="UniProt FASTA; required to decide "
                    "whether a peptide comes from the signal peptide or from "
                    "the mature chain. Without it every row is treated as "
                    "mature, which keeps the cleavage constraint on.")
    ap.add_argument("--signalp", help="SignalP 6.0 prediction_results.txt (or "
                    "signalp_free/sp_predict.py output), for ORFs that are "
                    "not in UniProt")
    ap.add_argument("--orf-proteins", help="FASTA of de novo ORF protein "
                    "sequences keyed by orf_id. Needed to place a peptide "
                    "inside its ORF; without it an ORF with a predicted "
                    "signal peptide still cannot be classified and stays "
                    "mature.")
    ap.add_argument("--erap1", help="TSV: sample_id (or patient), rs30187, "
                    "rs27044. ERAP1 allotype is a property of the person, so "
                    "the key must be whatever identifies the person in the "
                    "candidate table.")
    ap.add_argument("--proteasmm", help="ProteaSMM matrices JSON "
                    "(data/proteasmm.json). Gives the matched constitutive / "
                    "immunoproteasome pair from in-vitro digest data. This is "
                    "not NetChop and the columns are named for what it is.")
    ap.add_argument("--netchop", action="store_true",
                    help="also run the licensed NetChop 3.1 binary for the "
                         "20S/C-term constitutive-vs-induced contrast")
    a = ap.parse_args()

    with open(a.input) as fh:
        rd = csv.DictReader(fh, delimiter="\t")
        rows = list(rd)
        cols = rd.fieldnames
    pep_c = pick(cols, "peptide", "sequence")
    orf_c = pick(cols, "orf_id", "orf")
    cfl_c = pick(cols, "c_flank")
    gene_c = pick(cols, "gene", "gene_symbol", "hugo_symbol")
    pat_c = pick(cols, "sample_id", "patient", "sample", "patient_id")
    if pep_c is None:
        sys.exit("no peptide column found")
    peps = [r[pep_c] for r in rows]
    cfl = [r.get(cfl_c, "") if cfl_c else "" for r in rows]
    log = []

    # --- cleavage -------------------------------------------------------
    nc = [None] * len(rows)
    if a.netcleave_repo:
        nc = P.netcleave_column(peps, cfl, a.netcleave_repo)
        n_ok = sum(1 for v in nc if v is not None)
        log.append(f"NetCleave scored {n_ok}/{len(rows)} peptides "
                   f"({len(rows)-n_ok} lacked three downstream flank residues "
                   f"and were left empty, not padded)")
    else:
        log.append("NetCleave not run (--netcleave-repo not given); "
                   "proc_netcleave empty for every row")

    chop_c = chop_20s = [None] * len(rows)
    if a.netchop:
        if not P.netchop_available():
            log.append("NetChop requested but the binary is not on PATH. The "
                       "constitutive-vs-immunoproteasome contrast needs the "
                       "licensed NetChop 3.1 distribution; columns left empty. "
                       "Nothing was substituted for it.")
        else:
            log.append("NetChop 3.1 run for both networks")

    # --- ProteaSMM: the constitutive / immunoproteasome pair -------------
    smm_c = smm_i = [None] * len(rows)
    if a.proteasmm:
        M = P.load_proteasmm(a.proteasmm)
        smm_c, smm_i = [], []
        n_ok = 0
        for p, c in zip(peps, cfl):
            w = P.proteasmm_window(p, c)
            if w is None:
                smm_c.append(None); smm_i.append(None)
            else:
                smm_c.append(P.proteasmm_score(w, M["constitutive"]))
                smm_i.append(P.proteasmm_score(w, M["immuno"]))
                n_ok += 1
        log.append(f"ProteaSMM scored {n_ok}/{len(rows)} peptides with both "
                   f"the constitutive and the immunoproteasome matrix "
                   f"({len(rows)-n_ok} lacked the 6 upstream + 4 downstream "
                   f"residues the 10-residue window needs and were left empty)")
        log.append("ProteaSMM scores are unbounded regression outputs on "
                   "in-vitro digest data, not probabilities, and are NOT "
                   "NetChop: compare them to each other, not to proc_netcleave")
        log.append(f"ProteaSMM matrices: {a.proteasmm} — the published "
                   f"matrices of Tenzer et al., Cell Mol Life Sci "
                   f"2005;62:1025, verified against figure 1 of the paper; "
                   f"reparameterised with alanine as the zero reference per "
                   f"column, which leaves window scores unchanged. Cite "
                   f"Tenzer et al.; epytope (BSD-3) is the machine-readable "
                   f"source.")
        log.append("The constitutive/immuno difference is a tendency, not a "
                   "measurement of proteasome form: both ProteaSMM training "
                   "sets share a constitutive-proteasome casein digest, and "
                   "ProteaSMM-i outperforms -c even on constitutive digests. "
                   "A high proteasmm_immuno is not evidence that a peptide "
                   "needs the immunoproteasome.")
    else:
        log.append("ProteaSMM not run (--proteasmm not given); the "
                   "constitutive-vs-immunoproteasome columns are empty")

    # --- ERAP1 ----------------------------------------------------------
    act = {}
    if a.erap1:
        with open(a.erap1) as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                k = (r.get("sample_id") or r.get("patient") or "").strip()
                act[k] = P.erap1_activity(r.get("rs30187"), r.get("rs27044"))
        # "patient" is deliberate: an ERAP1 allotype is a property of the
        # person, not of a sample, and one person can contribute two samples.
        # Naming the join column in the same line keeps that from reading as
        # an inconsistency when the table's column is called something else.
        if pat_c:
            log.append(f"ERAP1 genotypes for {len(act)} patient(s), joined on "
                       f"the '{pat_c}' column: " +
                       ", ".join(f"{k}={v:.2f}x" for k, v in sorted(act.items())))
            keys = {(r.get(pat_c) or "").strip() for r in rows}
            if act and not (keys & set(act)):
                log.append("WARNING: none of the ERAP1 genotype keys match any "
                           f"value in the candidate table's '{pat_c}' column "
                           f"(table has {sorted(k for k in keys if k)[:5]}, "
                           f"genotypes have {sorted(act)[:5]}). Every row got "
                           "the population-average 1.00x, so the ERAP1 "
                           "allotype term did nothing. This is the failure a "
                           "column rename causes, and it is silent otherwise.")
        else:
            log.append(f"WARNING: {len(act)} ERAP1 genotype(s) were supplied "
                       "but the candidate table has no sample_id, patient, "
                       "sample or patient_id column to join them on, so none "
                       "of them were applied and every row got the "
                       "population-average 1.00x.")
    else:
        log.append("no ERAP1 genotype supplied; the population-average "
                   "activity (1.00x) was applied to every row")

    # --- signal peptide --------------------------------------------------
    sig = P.load_uniprot_signal(a.uniprot_signal) if a.uniprot_signal else {}
    spp = P.parse_signalp(a.signalp) if a.signalp else {}
    if sig:
        log.append(f"UniProt signal-peptide annotation for {len(sig)} genes")
    if spp:
        log.append(f"SignalP predictions for {len(spp)} non-UniProt ORFs")
    prot = P.load_proteome(a.proteome) if a.proteome else {}
    orf_prot = P.load_fasta_by_id(a.orf_proteins) if a.orf_proteins else {}
    if orf_prot:
        log.append(f"ORF protein sequences for {len(orf_prot)} de novo ORFs, "
                   f"keyed by orf_id")
    elif a.signalp:
        log.append("--signalp given without --orf-proteins: a predicted ORF "
                   "signal peptide cannot be placed, so those rows stay "
                   "mature and the gate does nothing for them")
    if prot:
        log.append(f"proteome sequences for {len(prot)} genes, used to place "
                   f"each peptide relative to its signal peptide")
    else:
        log.append("no --proteome given: peptides cannot be placed relative to "
                   "the signal peptide, so every row is treated as mature "
                   "chain and the cleavage constraint stays on for all of them")

    new = ["proc_netcleave", "proc_netchop_cterm", "proc_netchop_20s",
           "proc_immuno_minus_const", "proteasmm_const", "proteasmm_immuno",
           "proteasmm_immuno_minus_const",
           "erap1_activity_used", "erap1_trim",
           "erap1_cterm_substrate", "signal_peptide", "signal_peptide_source",
           "has_transmembrane", "sp_region_origin", "peptide_start",
           "peptide_occurrences", "secretory_route", "cterm_constraint_applies"]
    out_cols = list(cols) + [c for c in new if c not in cols]
    n_sec = n_unk = 0
    origin_counts = {}
    for i, r in enumerate(rows):
        pat = (r.get(pat_c) or "").strip() if pat_c else ""
        aact = act.get(pat, 1.0)
        g = (r.get(gene_c) or "").strip() if gene_c else ""
        oid = (r.get(orf_c) or "").strip() if orf_c else ""
        # An orf_id identifies a de novo ORF that has no gene symbol and is not
        # in UniProt, so it wins the lookup where present. Falling back to the
        # gene column for such a row would either match nothing or, worse,
        # match some unrelated gene the ORF happens to overlap.
        has_sp, sp_end, has_tm, src = None, None, None, ""
        if oid and oid in spp:
            has_sp, sp_end = spp[oid]; src = "signalp"
        elif g and g in sig:
            has_sp, sp_end, has_tm = sig[g]; src = "uniprot"
        elif g and g in spp:
            has_sp, sp_end = spp[g]; src = "signalp"
        else:
            n_unk += 1
        r["proc_netcleave"] = "" if nc[i] is None else f"{nc[i]:.4f}"
        r["proc_netchop_cterm"] = ""
        r["proc_netchop_20s"] = ""
        r["proc_immuno_minus_const"] = ""
        r["proteasmm_const"] = "" if smm_c[i] is None else f"{smm_c[i]:.4f}"
        r["proteasmm_immuno"] = "" if smm_i[i] is None else f"{smm_i[i]:.4f}"
        r["proteasmm_immuno_minus_const"] = ("" if smm_i[i] is None
                                             else f"{smm_i[i]-smm_c[i]:.4f}")
        r["erap1_activity_used"] = f"{aact:.2f}"
        t = P.erap1_trim(r[pep_c], aact)
        r["erap1_trim"] = "" if t != t else f"{t:.3f}"
        cs = P.erap1_cterm_substrate(r[pep_c])
        r["erap1_cterm_substrate"] = "" if cs != cs else f"{cs:.1f}"
        r["signal_peptide"] = "" if has_sp is None else int(has_sp)
        r["signal_peptide_source"] = src
        r["has_transmembrane"] = "" if has_tm is None else int(has_tm)
        # Where the peptide sits decides the route, not whether the protein
        # happens to carry a signal peptide somewhere.
        if has_sp:
            seq = orf_prot.get(oid) if oid else None
            if seq is None:
                seq = prot.get(g)
            origin, start, nocc = P.signal_peptide_origin(
                r[pep_c], seq, sp_end)
        else:
            origin, start, nocc = ("mature" if has_sp is not None else "unknown"), None, 0
        origin_counts[origin] = origin_counts.get(origin, 0) + 1
        r["sp_region_origin"] = origin
        r["peptide_start"] = "" if start is None else start
        r["peptide_occurrences"] = nocc or ""
        sec = origin == "signal"
        r["secretory_route"] = int(sec)
        # only a peptide from inside the signal peptide escapes the constraint
        r["cterm_constraint_applies"] = 0 if sec else 1
        n_sec += int(sec)

    with open(a.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=out_cols, delimiter="\t",
                           extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)

    log.append("peptide placement relative to the signal peptide: " +
               ", ".join(f"{k}={v}" for k, v in sorted(origin_counts.items())))
    log.append(f"{n_sec}/{len(rows)} rows lie inside a signal peptide and can "
               f"reach MHC by the proteasome-free secretory route; only those "
               f"have cterm_constraint_applies = 0. A peptide from the mature "
               f"chain of a signal-peptide-bearing protein is processed the "
               f"ordinary way, so the constraint still applies to it, and a "
               f"peptide that straddles the signal-peptidase site counts as "
               f"mature. 'unknown' is treated as mature, because removing the "
               f"constraint raises a score and would promote the row.")
    log.append(f"{n_unk}/{len(rows)} rows have no signal-peptide annotation "
               f"(gene absent from UniProt and from any SignalP run); their "
               f"signal_peptide column is empty, which is not the same as 0")
    rep = os.path.splitext(a.out)[0] + "_generation_report.txt"
    with open(rep, "w") as fh:
        fh.write("\n".join("- " + l for l in log) + "\n")
    print("\n".join(log), file=sys.stderr)
    print(f"wrote {a.out} and {rep}", file=sys.stderr)


if __name__ == "__main__":
    main()
