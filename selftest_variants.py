#!/usr/bin/env python3
"""Self-test for the variant and fusion classes, and for the novelty check.

    python selftest_variants.py

Runs variant_peptides.py and fusion_peptides.py over the committed example
dataset in examples/, whose answers are known by construction, and checks
that what comes out is what has to come out. No network, no MHCflurry, a few
seconds. It says nothing about the scoring model.

What it pins down:

  * a missense variant yields exactly the windows that touch the changed
    residue, and every one of them carries the new residue
  * a synonymous variant yields nothing, because every window of it is in the
    reference proteome
  * a one-base deletion on the MINUS strand frameshifts, and the residues
    before the deletion still match the reference protein, which is the test
    that strand handling is right
  * an intronic variant and a non-PASS variant are skipped, and counted
  * --keep-filtered brings the non-PASS one back
  * a six-frame hit is recorded, not dropped, for the classes that live in
    reference transcripts by construction
  * grep_hits finds OVERLAPPING occurrences, which `grep -o` alone does not
"""
from __future__ import annotations

import csv
import importlib.util
import os
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
EX = os.path.join(HERE, "examples")


def load(name):
    spec = importlib.util.spec_from_file_location(
        name, os.path.join(HERE, name + ".py"))
    m = importlib.util.module_from_spec(spec)
    sys.modules[name] = m
    spec.loader.exec_module(m)
    return m


def read_fasta(path):
    recs, name = {}, None
    for line in open(path):
        line = line.strip()
        if line.startswith(">"):
            name = line[1:]
            recs[name] = ""
        elif name:
            recs[name] += line
    return recs


def main():
    np_ = load("novel_peptides")
    ok, fail = [], []

    def check(name, cond, detail=""):
        (ok if cond else fail).append(name)
        print(f"  {'PASS' if cond else 'FAIL'}  {name}"
              + (f"   {detail}" if detail and not cond else ""))

    for need in ("variants.vcf", "fusions.tsv", "reference.gtf", "genome.fa",
                 "proteome.fa", "reference_transcripts.fa", "tpm.tsv",
                 "assembled.gtf", "counts_matrix.tsv"):
        if not os.path.exists(os.path.join(EX, need)):
            sys.exit(f"examples/{need} is missing. Run "
                     f"python examples/make_examples.py")

    prot = read_fasta(os.path.join(EX, "proteome.fa"))
    demo1 = next(v for k, v in prot.items() if "DEMO1" in k)
    demo2 = next(v for k, v in prot.items() if "DEMO2" in k)

    # ---- the overlapping-match bug in the novelty check -------------------
    with tempfile.TemporaryDirectory() as td:
        needles = sorted({demo1[i:i + 9] for i in range(0, 25)})
        hits = np_.grep_hits(needles, os.path.join(EX, "proteome.fa"),
                             protein=True)
        check("the novelty check finds overlapping peptides, not just "
              "non-overlapping ones",
              hits == set(needles),
              f"{len(needles) - len(hits)} of {len(needles)} overlapping "
              f"9mers were missed")

    with tempfile.TemporaryDirectory() as d:
        vout = os.path.join(d, "var.tsv")
        rep = os.path.join(d, "var_report.txt")
        cmd = [sys.executable, os.path.join(HERE, "variant_peptides.py"),
               "--vcf", os.path.join(EX, "variants.vcf"),
               "--reference-gtf", os.path.join(EX, "reference.gtf"),
               "--genome", os.path.join(EX, "genome.fa"),
               "--proteome", os.path.join(EX, "proteome.fa"),
               "--sixframe-fasta", os.path.join(EX, "reference_transcripts.fa"),
               "--reference-check", "sixframe",
               "--alleles", "HLA-A*02:01",
               "--expression", os.path.join(EX, "tpm.tsv"),
               "--lengths", "9", "--patient", "TEST",
               "--orf-fasta", os.path.join(d, "var.faa"),
               "--out", vout, "--report", rep]
        r = subprocess.run(cmd, capture_output=True, text=True)
        if r.returncode != 0:
            print(r.stdout, r.stderr)
            sys.exit("variant_peptides.py exited non-zero")
        rows = list(csv.DictReader(open(vout), delimiter="\t"))
        err, report = r.stderr, open(rep).read()

        subs = [x for x in rows if x["frame_support"] == "substitution"]
        fs = [x for x in rows if x["frame_support"] == "frameshift"]
        check("the missense variant gives nine 9mers, one per register",
              len(subs) == 9, f"{len(subs)}")
        check("every missense peptide spans the changed codon",
              all(0 <= int(x["junction_offset_in_peptide"]) < 9
                  for x in subs if x["junction_offset_in_peptide"] != ""))
        check("no missense peptide is in the reference protein",
              all(x["peptide"] not in demo1 for x in subs))
        check("the patient label reaches every row",
              rows and all(x["patient"] == "TEST" for x in rows))

        syn = [x for x in rows if "1036" in x["junction"]]
        check("the synonymous variant contributes nothing, because every "
              "window of it is in the reference", not syn,
              f"{len(syn)} rows survived")
        check("the synonymous windows were dropped by the proteome check, "
              "not simply never generated",
              "9 found in the reference proteome" in err
              or "dropped as present in the reference: 9" in report)

        check("the minus-strand deletion is called a frameshift",
              bool(fs) and all("3114" in x["junction"] for x in fs))
        check("the frameshift gives more than one window, because the whole "
              "tail is novel", len(fs) > 9, f"{len(fs)}")
        faa = read_fasta(os.path.join(d, "var.faa"))
        fsprot = [v for k, v in faa.items() if "DEMO2" in k]
        check("the mutant protein of the frameshift is written out",
              len(fsprot) == 1, f"{len(fsprot)} records")
        if fsprot:
            pre = os.path.commonprefix([fsprot[0], demo2])
            # Work out independently how many whole codons precede the
            # deletion on DEMO2's own strand. If the strand were handled the
            # wrong way round this number would be counted from the other
            # end of the transcript and the prefix would not match it.
            cdsx = np_.read_gtf_exons(os.path.join(EX, "reference.gtf"),
                                      feature="CDS")["DEMO2-201"]
            vpos = next(int(l.split("\t")[1]) for l in
                        open(os.path.join(EX, "variants.vcf"))
                        if not l.startswith("#") and "frameshift" in l)
            offs = [np_.genomic_to_tx(cdsx["exons"], vpos + k, "-")
                    for k in (0, 1)]
            expect = min(offs) // 3
            check("the residues before the minus-strand deletion match the "
                  "reference protein, for exactly as far as the deletion's "
                  "own codon, so the strand was handled right",
                  len(pre) == expect and expect > 5,
                  f"{len(pre)} residues agree, expected {expect}")
            check("the residues after it do not match the reference",
                  not fsprot[0].startswith(demo2[:len(pre) + 3]))

        check("the intronic variant is skipped and counted",
              "not inside this CDS" in err)
        check("the non-PASS variant is skipped and counted",
              "1 skipped: filtered out" in err)
        check("a six-frame hit is recorded rather than dropped for the "
              "frameshift tail",
              any(x["in_reference_sixframe"] == "yes" for x in rows)
              and "not dropped" in err)

        # --keep-filtered brings the non-PASS variant back
        kout = os.path.join(d, "var_kept.tsv")
        r2 = subprocess.run(cmd[:-4] + ["--keep-filtered", "--out", kout,
                                        "--report", os.path.join(d, "k.txt")],
                            capture_output=True, text=True)
        krows = (list(csv.DictReader(open(kout), delimiter="\t"))
                 if r2.returncode == 0 and os.path.exists(kout) else [])
        check("--keep-filtered translates the non-PASS variant as well",
              any("2050" in x["junction"] for x in krows),
              f"rc={r2.returncode}, {len(krows)} rows")

        # ---- fusions -----------------------------------------------------
        fout = os.path.join(d, "fus.tsv")
        r3 = subprocess.run(
            [sys.executable, os.path.join(HERE, "fusion_peptides.py"),
             "--fusions", os.path.join(EX, "fusions.tsv"),
             "--proteome", os.path.join(EX, "proteome.fa"),
             "--sixframe-fasta", os.path.join(EX, "reference_transcripts.fa"),
             "--reference-check", "sixframe", "--alleles", "HLA-A*02:01",
             "--expression", os.path.join(EX, "tpm.tsv"),
             "--lengths", "9", "--out", fout,
             "--report", os.path.join(d, "fus_report.txt")],
            capture_output=True, text=True)
        if r3.returncode != 0:
            print(r3.stdout, r3.stderr)
            sys.exit("fusion_peptides.py exited non-zero")
        frows = list(csv.DictReader(open(fout), delimiter="\t"))
        check("Arriba's format is detected from the header",
              "read as arriba" in r3.stderr)
        check("an in-frame fusion gives the eight windows that straddle the "
              "join", len(frows) == 8, f"{len(frows)}")
        check("every fusion peptide holds residues from both partners",
              all(1 <= int(x["junction_offset_in_peptide"]) <= 8
                  for x in frows))
        check("fusion peptides carry both gene names",
              all(x["gene"] == "DEMO1--DEMO2" for x in frows))
        check("a fusion takes the higher TPM of its two partners",
              all(x["tpm"] == "84.2" for x in frows),
              f"{sorted({x['tpm'] for x in frows})}")
        # STAR-Fusion's format, built here from the same fusion
        sf = os.path.join(d, "starfusion.tsv")
        with open(sf, "w") as fh:
            fh.write("#FusionName\tLeftGene\tLeftBreakpoint\tRightGene\t"
                     "RightBreakpoint\tCDS_LEFT_ID\tCDS_LEFT_RANGE\t"
                     "PROT_FUSION_TYPE\tFUSION_TRANSL\n")
            prot_fused = demo1[:30] + "QWERTYIPKLNMHGFDSACV"
            fh.write(f"DEMO1--DEMO2\tDEMO1\tchrEX:1150\tDEMO2\tchrEX:3100\t"
                     f"DEMO1-201\t1-90\tINFRAME\t{prot_fused}\n")
        sout = os.path.join(d, "sf.tsv")
        r4 = subprocess.run(
            [sys.executable, os.path.join(HERE, "fusion_peptides.py"),
             "--fusions", sf, "--proteome", os.path.join(EX, "proteome.fa"),
             "--reference-check", "proteome", "--alleles", "HLA-A*02:01",
             "--lengths", "9", "--out", sout,
             "--report", os.path.join(d, "sf_report.txt")],
            capture_output=True, text=True)
        srows = (list(csv.DictReader(open(sout), delimiter="\t"))
                 if r4.returncode == 0 and os.path.exists(sout) else [])
        check("STAR-Fusion's coding-effect table is read, with the "
              "breakpoint taken from CDS_LEFT_RANGE",
              "read as starfusion" in r4.stderr and len(srows) == 8,
              f"rc={r4.returncode}, {len(srows)} rows, "
              f"{r4.stderr.splitlines()[:2]}")

    # ---- the class switches ---------------------------------------------
    with tempfile.TemporaryDirectory() as d:
        def classes(extra):
            out = os.path.join(d, "c" + str(abs(hash(tuple(extra)))) + ".tsv")
            r = subprocess.run(
                [sys.executable, os.path.join(HERE, "novel_peptides.py"),
                 "--gtf", os.path.join(EX, "assembled.gtf"),
                 "--reference-gtf", os.path.join(EX, "reference.gtf"),
                 "--genome", os.path.join(EX, "genome.fa"),
                 "--proteome", os.path.join(EX, "proteome.fa"),
                 "--sixframe-fasta",
                 os.path.join(EX, "reference_transcripts.fa"),
                 "--reference-check", "sixframe", "--lengths", "9",
                 "--alleles", "HLA-A*02:01", "--out", out] + extra,
                capture_output=True, text=True)
            if r.returncode != 0 or not os.path.exists(out):
                return set(), r
            return ({x["origin"] for x in
                     csv.DictReader(open(out), delimiter="\t")}, r)

        both, _ = classes([])
        check("by default the GTF gives both the junction and the "
              "intergenic class",
              both == {"novel_junction", "novel_intergenic"}, f"{both}")
        only_ig, _ = classes(["--no-junction"])
        check("--no-junction leaves the intergenic class alone",
              only_ig == {"novel_intergenic"}, f"{only_ig}")
        only_j, _ = classes(["--no-intergenic"])
        check("--no-intergenic leaves the junction class alone",
              only_j == {"novel_junction"}, f"{only_j}")
        nc, rnc = classes(["--no-junction", "--no-intergenic", "--noncoding",
                           "--noncoding-biotypes", "lincRNA,lncRNA",
                           "--noncoding-genes", os.path.join(EX, "tpm.tsv")])
        check("the non-coding class survives the six-frame check, because a "
              "hit there is recorded and not dropped",
              nc == {"noncoding_orf"},
              f"{nc}; {rnc.stderr.splitlines()[-3:] if rnc else ''}")
        check("and those rows say so in in_reference_sixframe",
              "kept with in_reference_sixframe=yes" in (rnc.stderr if rnc
                                                        else ""))

    print(f"\n{len(ok)} passed, {len(fail)} failed")
    if fail:
        for f in fail:
            print(f"  FAILED: {f}")
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
