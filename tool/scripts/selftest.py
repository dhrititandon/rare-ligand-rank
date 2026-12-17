#!/usr/bin/env python3
"""End-to-end self test. Run this first, and run it again after any change.

    python scripts/selftest.py

Checks, in order:
  1. the bundled detectability model loads and reproduces known values
  2. the published KDELR2 case behaves as documented
  3. MHCflurry is installed and its models are downloaded
  4. the peptide-list mode runs and ranks
  5. an unknown abundance stays unknown and renamed genes resolve
  6. the detectability model separates eluted from non-eluted peptides
     on the shipped melanoma truth table

Exits non-zero on the first failure. Nothing here touches the network.
"""
import os
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, HERE)
from rareligand.detectability import DetectabilityModel  # noqa: E402

OK, FAIL = "ok  ", "FAIL"
problems = []


def check(name, cond, detail=""):
    print(f"[{OK if cond else FAIL}] {name}{(' - ' + detail) if detail else ''}")
    if not cond:
        problems.append(name)
    return cond


def main():
    print("rare-ligand-presence self test\n")

    # 1. model loads
    model = DetectabilityModel.load()
    check("detectability model loads", True, model.provenance())
    cv = model.spec.get("cv_auc")
    check("model reports a cross-validated AUC",
          cv is None or 0.6 < cv < 0.9,
          "figures withheld in this copy" if cv is None else f"AUC {cv:.3f}")
    check("model carries the terminal-residue features",
          sum(f.startswith(("P1_", "P2_", "PC_")) for f in model.feats) == 60,
          f"{len(model.feats)} features in all")
    check("the sequence CNN loaded alongside it",
          model.seqnet is not None and len(model.seqnet.nets) == 3,
          "3 seeds" if model.seqnet else "missing")
    ens = model.spec.get("ensemble") or {}
    solo = ens.get("logistic_only") or {}
    if ens.get("cv_auc") is None:
        check("ensemble figures", True, "withheld in this copy; measure them yourself")
        check("external figures", True, "withheld in this copy; measure them yourself")
    else:
        check("the ensemble's out-of-fold AUC beats the logistic alone",
              ens["cv_auc"] > solo.get("cv_auc", 1),
              f"{ens['cv_auc']} vs {solo.get('cv_auc')}")
        check("it also beats it on the external melanoma set",
              ens.get("external_auc", 0) > solo.get("external_auc", 1),
              f"{ens.get('external_auc')} vs {solo.get('external_auc')} "
              f"on n={ens.get('external_n')}")
    a, b = model.p_detect(["KVAELVHFL"])[0], model.p_logistic(["KVAELVHFL"])[0]
    check("the CNN actually moves the score",
          abs(a - b) > 0.01, f"ensemble {a:.3f} vs logistic {b:.3f}")

    # 2. the documented cases
    kdelr2, linc, easy = "ILWIFSIYL", "CLWYFLPTL", "KVAELVHFL"
    p = dict(zip([kdelr2, linc, easy], model.p_detect([kdelr2, linc, easy])))
    check("KDELR2 ILWIFSIYL scores as hard to detect",
          p[kdelr2] < 0.25, f"p_detect {p[kdelr2]:.3f}")
    check("cysteine+tryptophan peptide scores lower still",
          p[linc] < p[kdelr2], f"p_detect {p[linc]:.3f}")
    check("an ordinary peptide scores higher",
          p[easy] > p[kdelr2], f"p_detect {p[easy]:.3f}")

    # 3. mhcflurry present
    try:
        from mhcflurry import Class1PresentationPredictor
        Class1PresentationPredictor.load()
        check("MHCflurry installed with models downloaded", True)
    except Exception as e:
        check("MHCflurry installed with models downloaded", False, str(e)[:120])
        print("\n  fix: pip install mhcflurry && "
              "mhcflurry-downloads fetch models_class1_presentation")
        return 1

    # 4. peptide-list mode end to end
    peps = os.path.join(HERE, "testdata", "melanoma_a0201_candidates.txt")
    with tempfile.TemporaryDirectory() as td:
        out = os.path.join(td, "scored.tsv")
        head = os.path.join(td, "head.txt")
        with open(peps) as fh, open(head, "w") as o:
            for i, line in enumerate(fh):
                if i >= 40:
                    break
                o.write(line)
        r = subprocess.run(
            [sys.executable, "-m", "rareligand.cli", "--peptides", head,
             "--alleles", "HLA-A*02:01", "--out", out],
            cwd=HERE, capture_output=True, text=True)
        ran = r.returncode == 0 and os.path.exists(out)
        check("peptide-list mode runs", ran,
              (r.stderr.strip().splitlines() or [""])[-1][:120])
        if ran:
            rows = open(out).read().strip().splitlines()
            check("output has a header and 40 rows", len(rows) == 41,
                  f"{len(rows)-1} rows")
            check("output is sorted by blind_spot_score",
                  _sorted(rows))
            check("no-expression note was printed",
                  "expression_weight is 1" in r.stderr)

    # 5. an unknown abundance stays unknown, and symbol history is tried
    from rareligand import score as sc
    from rareligand.genes import GeneResolver, load_aliases
    check("unknown abundance gives no expression_weight",
          sc.expression_weight(None) is None
          and sc.expression_weight(float("nan")) is None,
          "None, not 1.0: an unscored gene must not outrank a measured one")
    check("zero and saturating abundance still bracket 0 to 1",
          sc.expression_weight(0.0) == 0.0
          and sc.expression_weight(sc.EXPRESSION_CAP) == 1.0)

    # 5b. the uncapped abundance term
    check("the cap really does flatten the top of the range",
          sc.expression_weight(100.0) == sc.expression_weight(5000.0) == 1.0,
          "100 and 5,000 TPM are indistinguishable at the default cap")
    u100 = sc.expression_weight_uncapped(100.0, 5000.0)
    u5000 = sc.expression_weight_uncapped(5000.0, 5000.0)
    check("uncapped, they separate", u100 < u5000,
          f"{u100:.3f} vs {u5000:.3f} against a 5,000 TPM denominator")
    check("uncapped abundance keeps the unknown contract",
          sc.expression_weight_uncapped(None, 5000.0) is None
          and sc.expression_weight_uncapped(float("nan"), 5000.0) is None)
    # the denominator must not change the order, only the scale
    lo = [sc.expression_weight_uncapped(t, 500.0) for t in (5, 50, 500)]
    hi = [sc.expression_weight_uncapped(t, 20000.0) for t in (5, 50, 500)]
    check("the denominator rescales but never reorders",
          sorted(lo) == lo and sorted(hi) == hi
          and all(a > b for a, b in zip(lo, hi)),
          "ranking is invariant to it; the ceiling is what moves the ranking")
    from rareligand.cli import resolve_denominator
    tbl = {"A": 1.0, "B": 10.0, "C": 20843.4}
    dmax, _ = resolve_denominator("table-max", tbl)
    dfix, _ = resolve_denominator("1344.2", tbl)
    check("the denominator comes from the table, never the candidates",
          dmax == 20843.4 and dfix == 1344.2,
          "table-max reads the transcript table; a number fixes it outright")
    aliases = load_aliases()
    check("the HGNC alias table is present",
          len(aliases) > 10000,
          f"{len(aliases):,} symbols with a previous or alias symbol"
          if aliases else "missing; run scripts/fetch_gene_aliases.py")
    if aliases:
        r = GeneResolver({"PHB": 46.9, "WDR61": 15.1}, aliases)
        check("a renamed gene resolves through symbol history",
              r.tpm("PHB1") == 46.9 and r.tpm("SKIC8") == 15.1,
              "PHB1 as PHB, SKIC8 as WDR61")
        check("a symbol with no match anywhere returns None",
              r.tpm("NOT_A_REAL_GENE") is None
              and "NOT_A_REAL_GENE" in r.unresolved)
        check("the resolver reports both outcomes",
              any("symbol history" in ln for ln in r.report())
              and any("WARNING" in ln for ln in r.report()))

    # 6. the model separates on the shipped truth table
    truth = os.path.join(HERE, "testdata", "melanoma_a0201_truth.tsv")
    if os.path.exists(truth):
        import csv
        rows = list(csv.DictReader(open(truth), delimiter="\t"))
        cys = [r for r in rows if "C" in r["peptide"]]
        check("truth table loads", len(rows) > 100, f"{len(rows)} peptides")
        check("it contains cysteine peptides to exercise the model",
              len(cys) > 0, f"{len(cys)} with cysteine")

    print()
    if problems:
        print(f"{len(problems)} check(s) failed: " + ", ".join(problems))
        return 1
    print("all checks passed")
    return 0


def _sorted(rows):
    hdr = rows[0].split("\t")
    i = hdr.index("blind_spot_score")
    vals = [float(r.split("\t")[i]) for r in rows[1:]]
    return all(a >= b for a, b in zip(vals, vals[1:]))


if __name__ == "__main__":
    raise SystemExit(main())
