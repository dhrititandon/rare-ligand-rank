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
    rp_ = load("run_pipeline")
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
        check("output tables use unix line endings, so awk and cut can "
              "filter on the last column",
              b"\r" not in open(vout, "rb").read())
        check("the sample_id label reaches every row",
              rows and all(x["sample_id"] == "TEST" for x in rows))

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
        check("a fusion falls back to the higher TPM of its two partners when "
              "the table has no row for the junction",
              all(x["tpm"] == "84.2" for x in frows),
              f"{sorted({x['tpm'] for x in frows})}")

        # ---- the junction's own abundance beats the partner fallback ------
        # Two junctions of one gene pair encode different peptides and can
        # differ in abundance by orders of magnitude, so a row for the
        # junction must win over the partner genes.
        OID = "DEMO1--DEMO2|chrEX:1150|chrEX:3100"

        def fusion_tpms(table_rows, name):
            """Run the class against an abundance table and return its tpms."""
            p = os.path.join(d, name)
            with open(p, "w") as fh:
                fh.write("transcript_id\ttpm\n")
                for k, v in table_rows:
                    fh.write(f"{k}\t{v}\n")
            out = os.path.join(d, name + ".out")
            r = subprocess.run(
                [sys.executable, os.path.join(HERE, "fusion_peptides.py"),
                 "--fusions", os.path.join(EX, "fusions.tsv"),
                 "--proteome", os.path.join(EX, "proteome.fa"),
                 "--alleles", "HLA-A*02:01", "--expression", p,
                 "--lengths", "9", "--out", out],
                capture_output=True, text=True)
            if r.returncode != 0:
                return None, r
            return sorted({x["tpm"] for x in
                           csv.DictReader(open(out), delimiter="\t")}), r

        partners = [("DEMO1", "84.2"), ("DEMO2", "31.7")]
        got, _ = fusion_tpms([(OID, "7.5")] + partners, "abund_junction.tsv")
        check("the junction's own row is used instead of either partner",
              got == ["7.5"], f"{got}")

        got, _ = fusion_tpms([("FUS|" + OID, "9.25")] + partners,
                             "abund_tagged.tsv")
        check("a quantifier's tagged junction id is matched too",
              got == ["9.25"], f"{got}")

        got, _ = fusion_tpms([("X|" + OID, "1.5"), ("Y|" + OID, "2.5")]
                             + partners, "abund_ambiguous.tsv")
        check("two tagged ids claiming one junction are not resolved "
              "arbitrarily; the partner fallback applies",
              got == ["84.2"], f"{got}")

        got, _ = fusion_tpms([(OID, "7.5")], "abund_nopartners.tsv")
        check("the junction's row is enough on its own, with no partner rows",
              got == ["7.5"], f"{got}")

        # the id column is read by position, so a transcript_id-keyed table
        # works where insisting on 'gene_symbol' left every row empty
        gl = os.path.join(d, "abund_genelevel.tsv")
        with open(gl, "w") as fh:
            fh.write("gene_symbol\ttpm\nDEMO1\t84.2\nDEMO2\t31.7\n")
        out = os.path.join(d, "abund_genelevel.out")
        subprocess.run(
            [sys.executable, os.path.join(HERE, "fusion_peptides.py"),
             "--fusions", os.path.join(EX, "fusions.tsv"),
             "--proteome", os.path.join(EX, "proteome.fa"),
             "--alleles", "HLA-A*02:01", "--expression", gl,
             "--lengths", "9", "--out", out],
            capture_output=True, text=True)
        check("a gene-level table keyed on gene_symbol still works",
              sorted({x["tpm"] for x in
                      csv.DictReader(open(out), delimiter="\t")}) == ["84.2"])

        # ---- the alias map itself ----------------------------------------
        sys.path.insert(0, HERE)
        from fusion_peptides import untagged_fusion_keys
        check("an un-tagged alias is registered for a tagged fusion id",
              untagged_fusion_keys({"FUS|A--B|c1:1|c2:2": 1.0})
              == {"A--B|c1:1|c2:2": "FUS|A--B|c1:1|c2:2"})
        check("an alias that is already a key of its own is left alone",
              untagged_fusion_keys({"FUS|A--B|c1:1|c2:2": 1.0,
                                    "A--B|c1:1|c2:2": 2.0}) == {})
        check("an alias two tagged ids would both claim is dropped",
              untagged_fusion_keys({"X|A--B|c1:1|c2:2": 1.0,
                                    "Y|A--B|c1:1|c2:2": 2.0}) == {})
        check("a plain gene symbol produces no alias",
              untagged_fusion_keys({"DEMO1": 1.0, "A--B": 2.0}) == {})

        # ---- the scorer's abundance key ----------------------------------
        # Keying on the gene symbol alone gave every junction of a pair the
        # most abundant junction's weight.
        from rank_candidates import abundance_key
        check("the junction is folded into the scorer's abundance key",
              abundance_key("MYB--NFIB", "chr6:1|chr9:2")
              == "MYB--NFIB|chr6:1|chr9:2")
        check("a row with no junction keys on the gene alone",
              abundance_key("TP53", "") == "TP53")
        check("a key that already carries the junction is not doubled",
              abundance_key("A--B|chr1:1|chr2:2", "chr1:1|chr2:2")
              == "A--B|chr1:1|chr2:2")
        check("no gene means no key, junction or not",
              abundance_key("", "chr1:1|chr2:2") == "")
        check("two junctions of one pair get different abundance keys",
              abundance_key("A--B", "chr1:1|chr2:2")
              != abundance_key("A--B", "chr1:9|chr2:2"))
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
                 "--reference-check", "sixframe", "--six-frame",
                 "--lengths", "9",
                 "--alleles", "HLA-A*02:01", "--out", out] + extra,
                capture_output=True, text=True)
            if r.returncode != 0 or not os.path.exists(out):
                r.peptides = set()
                return set(), r
            rows_ = list(csv.DictReader(open(out), delimiter="\t"))
            r.peptides = {x["peptide"] for x in rows_}
            return {x["origin"] for x in rows_}, r

        def peptides_of(r):
            return getattr(r, "peptides", set())

        both, _ = classes([])
        check("by default the GTF gives both the junction and the "
              "unannotated class",
              both == {"novel_junction", "unannotated"}, f"{both}")
        only_ig, _ = classes(["--no-junction"])
        check("--no-junction leaves the unannotated class alone",
              only_ig == {"unannotated"}, f"{only_ig}")
        only_j, _ = classes(["--no-unannotated"])
        check("--no-unannotated leaves the junction class alone",
              only_j == {"novel_junction"}, f"{only_j}")
        nc, rnc = classes(["--no-junction", "--no-unannotated", "--noncoding",
                           "--noncoding-biotypes", "lincRNA,lncRNA",
                           "--noncoding-genes", os.path.join(EX, "tpm.tsv")])
        check("the non-coding class survives the six-frame check, because a "
              "hit there is recorded and not dropped",
              nc == {"noncoding_orf"},
              f"{nc}; {rnc.stderr.splitlines()[-3:] if rnc else ''}")
        kept_plain = peptides_of(rnc)
        f3 = np_.translate(read_fasta(
            os.path.join(EX, "reference_transcripts.fa"))["DEMO1-201"][2:])
        planted = {p for p in kept_plain if len(p) == 9 and p in f3}
        check("the example really does plant a coding-frame peptide in the "
              "lincRNA ORF", len(planted) == 1, f"{sorted(planted)}")
        check("under --six-frame those rows say so in in_reference_sixframe",
              "kept with in_reference_sixframe=yes" in (rnc.stderr if rnc
                                                        else ""))

        # --six-frame-coding: the CDS of the coding transcripts and nothing
        # else. The lincRNA is not in that set, so a hit is evidence and the
        # row is dropped; the one 9mer planted from DEMO1's coding frame is
        # the only row that should go.
        cds = os.path.join(d, "cds.fa")
        subprocess.run(
            [sys.executable, os.path.join(HERE, "make_transcriptome.py"),
             "--reference-gtf", os.path.join(EX, "reference.gtf"),
             "--genome", os.path.join(EX, "genome.fa"),
             "--feature", "CDS", "--out", cds], capture_output=True,
            text=True, check=True)
        cds_recs = read_fasta(cds)
        cds_ids = {k.split()[0] for k in cds_recs}
        check("a CDS FASTA holds the coding transcripts and not the lincRNA",
              cds_ids == {"DEMO1-201", "DEMO2-201"}, f"{cds_ids}")

        def coding_run(extra, tag):
            out = os.path.join(d, f"cd_{tag}.tsv")
            r = subprocess.run(
                [sys.executable, os.path.join(HERE, "novel_peptides.py"),
                 "--gtf", os.path.join(EX, "assembled.gtf"),
                 "--reference-gtf", os.path.join(EX, "reference.gtf"),
                 "--genome", os.path.join(EX, "genome.fa"),
                 "--proteome", os.path.join(EX, "proteome.fa"),
                 "--sixframe-fasta", cds, "--six-frame-coding",
                 "--reference-check", "sixframe", "--lengths", "9",
                 "--alleles", "HLA-A*02:01", "--out", out] + extra,
                capture_output=True, text=True)
            got = ({x["peptide"] for x in
                    csv.DictReader(open(out), delimiter="\t")}
                   if r.returncode == 0 and os.path.exists(out) else set())
            return got, r

        kept_c, rc = coding_run(
            ["--no-junction", "--no-unannotated", "--noncoding",
             "--noncoding-biotypes", "lincRNA,lncRNA",
             "--noncoding-genes", os.path.join(EX, "tpm.tsv")], "nc")
        check("--six-frame-coding says the search set is the CDS of the "
              "coding transcripts",
              "the search set is the CDS of the 2 protein-coding transcripts"
              in (rc.stderr if rc else ""), f"{(rc.stderr or '')[-600:]}")
        check("and it drops the peptide planted from a coding frame",
              planted and not (planted & kept_c),
              f"{sorted(planted & kept_c)}")
        check("and keeps the rest of the class, instead of emptying it",
              len(kept_c) == len(kept_plain) - 1,
              f"{len(kept_c)} kept of {len(kept_plain)}")
        check("so no row survives carrying in_reference_sixframe",
              "kept with in_reference_sixframe=yes" not in
              (rc.stderr if rc else ""))

    # ---- what the two six-frame search sets differ on -----------------------
    # Three loci carrying the same sequence: a lincRNA, a processed pseudogene
    # copy of it, and a protein-coding gene whose CDS carries it OUT of the
    # annotated frame. --six-frame searches all three and can only say yes for
    # the lincRNA's own peptides, so it records them. --six-frame-coding
    # searches the CDS alone, so a hit names the coding transcript and the row
    # is dropped -- and when the only copy is the pseudogene, there is no hit
    # and the row stands.
    with tempfile.TemporaryDirectory() as d:
        linc = ("ATG" + "GGTCTTGATGCAATGCCTACTAGAATGTCATTGCCTAGAACTGGAGCT"
                + "TGCGATTTGCCAAGAACTATGGGTCTTGATGCAATGCCTACTAGAATG" + "TAA")
        pad = "N" * 50
        # the coding copy is shifted by one base, so the shared sequence is in
        # an alternative frame of the CDS and the annotated protein misses it
        coding = "ATG" + "A" + linc + "TAA"
        # an unrelated coding gene, so that the CDS search set is never empty
        other = "ATG" + "GCTGCTGCTGCTGCTGCTGCTGCTGCTGCTGCTGCT" * 2 + "TAA"
        genome = linc + pad + linc + pad + coding + pad + other
        p2 = len(linc) + len(pad) + 1
        p3 = p2 + len(linc) + len(pad)
        p4 = p3 + len(coding) + len(pad)

        def feat(start_, end_, tid, gene, biotype, feature="exon"):
            attrs = (f'gene_id "{gene}"; transcript_id "{tid}"; '
                     f'gene_name "{gene}"; gene_type "{biotype}"; '
                     f'transcript_type "{biotype}";')
            return "\t".join(["chrP", "test", feature, str(start_), str(end_),
                               ".", "+", ".", attrs]) + "\n"
        base = [feat(1, len(linc), "LINC-201", "LINCP", "lincRNA"),
                feat(p2, p2 + len(linc) - 1, "PSEUDO-201", "PSEUDOP",
                     "processed_pseudogene"),
                feat(p4, p4 + len(other) - 1, "OTHER-201", "OTHERP",
                     "protein_coding"),
                feat(p4, p4 + len(other) - 1, "OTHER-201", "OTHERP",
                     "protein_coding", "CDS")]
        with_coding = base + [
            feat(p3, p3 + len(coding) - 1, "CODING-201", "CODINGP",
                 "protein_coding"),
            feat(p3, p3 + len(coding) - 1, "CODING-201", "CODINGP",
                 "protein_coding", "CDS")]
        gp = os.path.join(d, "g.fa")
        with open(gp, "w") as fh:
            fh.write(">chrP\n" + genome + "\n")
        prot = os.path.join(d, "prot.fa")
        with open(prot, "w") as fh:
            fh.write(">sp|P00001|NOTHING\nMMMMMMMMMMMMMMMMMMMM\n")
        genes = os.path.join(d, "genes.tsv")
        with open(genes, "w") as fh:
            fh.write("gene_symbol\ttpm\nLINCP\t10\n")

        def setup(lines, tag):
            g = os.path.join(d, f"ref_{tag}.gtf")
            with open(g, "w") as fh:
                fh.writelines(lines)
            tx = os.path.join(d, f"tx_{tag}.fa")
            subprocess.run(
                [sys.executable, os.path.join(HERE, "make_transcriptome.py"),
                 "--reference-gtf", g, "--genome", gp, "--out", tx],
                capture_output=True, text=True, check=True)
            cds = os.path.join(d, f"cds_{tag}.fa")
            r = subprocess.run(
                [sys.executable, os.path.join(HERE, "make_transcriptome.py"),
                 "--reference-gtf", g, "--genome", gp, "--feature", "CDS",
                 "--out", cds], capture_output=True, text=True)
            return g, tx, (cds if r.returncode == 0 else "")

        def nc_run(gtf_, fasta, mode, tag):
            out = os.path.join(d, f"nc_{tag}.tsv")
            r = subprocess.run(
                [sys.executable, os.path.join(HERE, "novel_peptides.py"),
                 "--gtf", gtf_, "--reference-gtf", gtf_, "--genome", gp,
                 "--proteome", prot, "--sixframe-fasta", fasta,
                 f"--{mode}",
                 "--reference-check", "sixframe", "--lengths", "9",
                 "--no-junction", "--no-unannotated", "--noncoding",
                 "--noncoding-biotypes", "lincRNA",
                 "--noncoding-genes", genes, "--min-orf-aa", "20",
                 "--out", out,
                 "--dropped-out", os.path.join(d, f"drop_{tag}.tsv")],
                capture_output=True, text=True)
            got = ({x["peptide"] for x in
                    csv.DictReader(open(out), delimiter="\t")}
                   if r.returncode == 0 and os.path.exists(out) else set())
            return got, r

        g_c, tx_c, cds_c = setup(with_coding, "coding")
        g_p, tx_p, cds_p = setup(base, "pseudo")

        all_kept, r_all = nc_run(g_c, tx_c, "six-frame", "all")
        cod_kept, r_cod = nc_run(g_c, cds_c, "six-frame-coding", "cod")
        pseudo_kept, r_ps = nc_run(g_p, cds_p, "six-frame-coding", "ps")

        check("--six-frame searches every annotated transcript, so the "
              "lincRNA's own peptides hit and are recorded, not dropped",
              len(all_kept) > 0 and "kept with in_reference_sixframe=yes"
              in (r_all.stderr or ""), f"{len(all_kept)} kept")
        check("--six-frame-coding drops them when a coding CDS carries the "
              "sequence, even out of the annotated frame", not cod_kept,
              f"{len(cod_kept)} survived; {(r_cod.stderr or '')[-300:]}")
        dropped_rows = list(csv.DictReader(
            open(os.path.join(d, "drop_cod.tsv")), delimiter="\t"))
        check("and the ledger names the coding transcript and frame it "
              "matched, so the verdict can be checked",
              dropped_rows and all(
                  r["drop_matched"].startswith("CODING-201 frame ")
                  and r["drop_reason"]
                  == "in a six-frame translation of the reference"
                  for r in dropped_rows),
              f"{dropped_rows[0]['drop_matched'] if dropped_rows else 'none'}")
        check("with only a pseudogene copy there is no coding hit at all, so "
              "the rows stand instead of being dropped for matching a "
              "sequence nothing translates", len(pseudo_kept) > 0,
              f"rc={r_ps.returncode}; {(r_ps.stderr or '')[-300:]}")

        missing = subprocess.run(
            [sys.executable, os.path.join(HERE, "novel_peptides.py"),
             "--gtf", g_c, "--reference-gtf", g_c, "--genome", gp,
             "--proteome", prot, "--sixframe-fasta", tx_c,
             "--reference-check", "sixframe", "--lengths", "9",
             "--out", os.path.join(d, "nomode.tsv")],
            capture_output=True, text=True)
        check("a six-frame check with neither flag is refused, so which "
              "search set a run used is always on the command",
              missing.returncode != 0
              and "--six-frame or --six-frame-coding" in missing.stderr,
              f"rc={missing.returncode}; {(missing.stderr or '')[-200:]}")
        both = subprocess.run(
            [sys.executable, os.path.join(HERE, "novel_peptides.py"),
             "--gtf", g_c, "--reference-gtf", g_c, "--genome", gp,
             "--proteome", prot, "--sixframe-fasta", tx_c,
             "--reference-check", "sixframe", "--lengths", "9",
             "--six-frame", "--six-frame-coding",
             "--out", os.path.join(d, "bothmode.tsv")],
            capture_output=True, text=True)
        check("and naming both at once is refused too",
              both.returncode != 0 and "not allowed with" in both.stderr,
              f"rc={both.returncode}")

        # The GTF carries both gene_type and transcript_type. A retained
        # intron of a protein-coding gene is a transcript of a coding gene
        # and is not itself coding, and the six-frame set must be built on
        # the transcript's own type, not the gene's.
        ri = os.path.join(d, "ri.gtf")
        with open(ri, "w") as fh:
            fh.writelines(base)
            fh.write("\t".join(
                ["chrP", "test", "exon", "1", str(len(linc)), ".", "+", ".",
                 'gene_id "CODINGP"; transcript_id "RI-201"; '
                 'gene_type "protein_coding"; gene_name "CODINGP"; '
                 'transcript_type "retained_intron";']) + "\n")
        bt = np_.read_gtf_exons(ri)
        check("a retained intron of a coding gene is typed on the "
              "transcript, not on the gene",
              bt["RI-201"]["biotype"] == "retained_intron"
              and bt["RI-201"]["gene_biotype"] == "protein_coding",
              f"{bt['RI-201'].get('biotype')}")

    # ---- the selection filter and transcript ids ----------------------------
    with tempfile.TemporaryDirectory() as d:
        sel = {"ENST00000000001": ("unique", "3.0", "")}
        nover = rp_.selection_index(sel)
        versioned = {"transcript": "ENST00000000001.4", "gene": "LINCX",
                     "origin": "noncoding_orf"}
        check("a versioned candidate matches an unversioned selection, which "
              "is how every public supplementary table is keyed",
              rp_.match_selection(versioned, sel, nover, {})
              == "ENST00000000001")
        sibling = {"transcript": "ENST00000000002.1", "gene": "LINCX",
                   "origin": "noncoding_orf"}
        check("an isoform that was not itself selected does not match on its "
              "own", rp_.match_selection(sibling, sel, nover, {}) == "")
        check("the selection table's own spelling is what comes back, so the "
              "row can be looked up in it",
              rp_.match_selection(versioned, sel, nover, {}) in sel)
        unrelated = {"transcript": "ENST00000000003.1", "gene": "OTHER",
                     "origin": "noncoding_orf"}
        check("an unrelated transcript still matches nothing",
              rp_.match_selection(unrelated, sel, nover, {}) == "")

    # ---- tile by gene, filter by transcript --------------------------------
    # The non-coding class admits a transcript because its GENE is in the
    # abundance table and then tiles every isoform; a transcript-level table
    # names only the isoforms it quantified. Both the selection filter and the
    # abundance join have to agree with that, or an isoform is built and then
    # discarded, or built and left with no abundance -- which the scorer reads
    # as the maximum weight, not as a missing value.
    with tempfile.TemporaryDirectory() as d:
        orf = ("ATG" + "CATTTGTGGCATTCTGCTACTTCTTTG"
               + "GCTACTTCTTTGCATTTGTGGCATTCTGCTACTTCTTTGGCTACT" + "TAA")
        gtf = os.path.join(d, "two_isoforms.gtf")
        with open(gtf, "w") as fh:
            for tid in ("ENST00000416982.1", "ENST00000669109.1"):
                fh.write("\t".join(
                    ["chrI", "test", "exon", "1", str(len(orf)), ".", "+", ".",
                     f'gene_id "ENSG00000249456.1"; transcript_id "{tid}"; '
                     f'gene_name "LINC01287"; gene_type "lncRNA"; '
                     f'transcript_type "lncRNA";']) + "\n")
        gen = os.path.join(d, "g.fa")
        with open(gen, "w") as fh:
            fh.write(">chrI\n" + orf + "\n")
        # a transcript-level table that quantified only the other isoform
        expr = os.path.join(d, "expr.tsv")
        with open(expr, "w") as fh:
            fh.write("transcript_id\ttpm\nENST00000669109.1\t7.5\n")
        prot = os.path.join(d, "p.fa")
        with open(prot, "w") as fh:
            fh.write(">sp|P1|X\nMMMMMMMMMM\n")
        genes = os.path.join(d, "genes.tsv")
        with open(genes, "w") as fh:
            fh.write("gene_symbol\ttpm\nLINC01287\t7.5\n")
        out = os.path.join(d, "iso.tsv")
        r = subprocess.run(
            [sys.executable, os.path.join(HERE, "novel_peptides.py"),
             "--gtf", gtf, "--reference-gtf", gtf, "--genome", gen,
             "--proteome", prot, "--reference-check", "proteome",
             "--lengths", "9", "--no-junction", "--no-unannotated",
             "--noncoding", "--noncoding-biotypes", "lncRNA",
             "--noncoding-genes", genes, "--min-orf-aa", "20",
             "--expression", expr, "--out", out],
            capture_output=True, text=True)
        iso = (list(csv.DictReader(open(out), delimiter="\t"))
               if r.returncode == 0 and os.path.exists(out) else [])
        # The two isoforms share the ORF, so the shared peptides are tiled
        # once and attributed to one of them -- here ENST00000416982.1, while
        # the table quantified ENST00000669109.1. That is the HLWHSATSL case
        # exactly.
        check("the shared ORF is attributed to one isoform, and it is not "
              "the one the table quantified",
              {x["transcript"] for x in iso} == {"ENST00000416982.1"},
              f"{ {x['transcript'] for x in iso} }; rc={r.returncode}")
        sib = [x for x in iso if x["transcript"] == "ENST00000416982.1"]
        sel_g = rp_.selected_genes_from_gtf(
            gtf, {"ENST00000669109.1": ("unique", "", "")},
            rp_.selection_index({"ENST00000669109.1": ("unique", "", "")}))
        check("the selected isoform resolves to its gene through the GTF, so "
              "the sibling that was tiled is not discarded",
              sel_g == {"LINC01287": "ENST00000669109.1"}, f"{sel_g}")
        check("and that works off an unversioned selection too, which is how "
              "a supplementary table is keyed",
              rp_.selected_genes_from_gtf(
                  gtf, {"ENST00000669109": ("unique", "", "")},
                  rp_.selection_index({"ENST00000669109": ("unique", "", "")}))
              == {"LINC01287": "ENST00000669109"})
        check("the isoform the table never quantified takes its gene's "
              "abundance instead of no abundance at all",
              sib and all(x["tpm"] == "7.5"
                          and x["tpm_source"] == "sibling_isoform"
                          for x in sib),
              f"{sib[0]['tpm'] if sib else 'none'} "
              f"{sib[0]['tpm_source'] if sib else ''}")
        check("and the fallback can be turned off, which is what leaves them "
              "empty", "sibling_isoform" in (r.stderr or ""))

        off = os.path.join(d, "iso_off.tsv")
        subprocess.run(
            [sys.executable, os.path.join(HERE, "novel_peptides.py"),
             "--gtf", gtf, "--reference-gtf", gtf, "--genome", gen,
             "--proteome", prot, "--reference-check", "proteome",
             "--lengths", "9", "--no-junction", "--no-unannotated",
             "--noncoding", "--noncoding-biotypes", "lncRNA",
             "--noncoding-genes", genes, "--min-orf-aa", "20",
             "--expression", expr, "--out", off,
             "--no-abundance-gene-fallback"], capture_output=True, text=True)
        off_sib = [x for x in csv.DictReader(open(off), delimiter="\t")
                   if x["transcript"] == "ENST00000416982.1"]
        check("--no-abundance-gene-fallback leaves them empty",
              off_sib and all(x["tpm"] == "" for x in off_sib),
              f"{off_sib[0]['tpm'] if off_sib else 'none'}")

    # ---- the unannotated class measured against genes or against exons -------------
    with tempfile.TemporaryDirectory() as d:
        def unannotated_transcripts(mode):
            out = os.path.join(d, f"ig_{mode}.tsv")
            r = subprocess.run(
                [sys.executable, os.path.join(HERE, "novel_peptides.py"),
                 "--gtf", os.path.join(EX, "assembled.gtf"),
                 "--reference-gtf", os.path.join(EX, "reference.gtf"),
                 "--genome", os.path.join(EX, "genome.fa"),
                 "--proteome", os.path.join(EX, "proteome.fa"),
                 "--sixframe-fasta",
                 os.path.join(EX, "reference_transcripts.fa"),
                 "--reference-check", "sixframe", "--six-frame",
                 "--lengths", "9",
                 "--alleles", "HLA-A*02:01", "--no-junction",
                 "--unannotated-vs", mode, "--unannotated-pad", "0",
                 "--out", out], capture_output=True, text=True)
            if r.returncode != 0 or not os.path.exists(out):
                return set(), r
            return ({x["transcript"] for x in
                     csv.DictReader(open(out), delimiter="\t")
                     if x["origin"] == "unannotated"}, r)

        g_t, _ = unannotated_transcripts("gene")
        e_t, _ = unannotated_transcripts("exon")
        check("--unannotated-vs gene excludes a locus inside an intron",
              g_t == {"MSTRG.3.1"}, f"{sorted(g_t)}")
        check("--unannotated-vs exon includes it, because it overlaps no "
              "reference exon",
              e_t == {"MSTRG.3.1", "MSTRG.4.1"}, f"{sorted(e_t)}")

    # ---- counts to TPM ---------------------------------------------------
    with tempfile.TemporaryDirectory() as d:
        counts = os.path.join(d, "counts.tsv")
        gtf = os.path.join(d, "te.gtf")
        with open(counts, "w") as fh:
            fh.write("transcript_id\tA\tB\n"
                     "SHORT\t12\t0\n"      # 300 bp
                     "LONG\t100\t50\n"     # 3000 bp
                     "ABSENT\t7\t7\n")     # not in the GTF
        with open(gtf, "w") as fh:
            fh.write('chrEX\trmsk\texon\t5601\t5900\t.\t+\t.\t'
                     'gene_id "T"; transcript_id "SHORT";\n'
                     'chrEX\trmsk\texon\t1\t3000\t.\t+\t.\t'
                     'gene_id "T"; transcript_id "LONG";\n')
        out = os.path.join(d, "tpm.tsv")
        r = subprocess.run(
            [sys.executable, os.path.join(HERE, "counts_to_tpm.py"),
             "--counts", counts, "--gtf", gtf, "--min-length", "10",
             "--out", out, "--report", os.path.join(d, "rep.txt")],
            capture_output=True, text=True)
        got = ({x["transcript_id"]: x for x in
                csv.DictReader(open(out), delimiter="\t")}
               if r.returncode == 0 and os.path.exists(out) else {})
        # rates: 12/0.3 = 40 and 100/3 = 33.33, so 54.5% and 45.5% of sample A
        check("counts become TPM by length, not by library size",
              got and abs(float(got["SHORT"]["A"]) - 545454.5455) < 1
              and abs(float(got["LONG"]["A"]) - 454545.4545) < 1,
              f"rc={r.returncode}, {list(got)}")
        check("a short feature with fewer counts can outrank a long one with "
              "more, which is the whole point",
              got and float(got["SHORT"]["A"]) > float(got["LONG"]["A"]))
        check("ids with no length in the annotation are dropped and counted",
              "ABSENT" not in got and "no length in the annotation"
              in r.stderr)
        check("each sample sums to a million",
              got and abs(sum(float(v["B"]) for v in got.values())
                          - 1e6) < 1)

    # ---- the highlight column -------------------------------------------
    with tempfile.TemporaryDirectory() as d:
        out = os.path.join(d, "sel.tsv")
        r = subprocess.run(
            [sys.executable, os.path.join(HERE, "select_abundance.py"),
             "--matrix", os.path.join(EX, "counts_matrix.tsv"),
             "--group", "WT=WT_1,WT_2", "--group", "Mut=Mut_1,Mut_2",
             "--test", "Mut", "--reference", "WT", "--mode", "unique",
             "--min-samples", "1",
             "--highlight-on", "Mut_1", "--highlight-any", "Mut_2",
             "--out", out, "--stats", os.path.join(d, "stats.tsv")],
            capture_output=True, text=True)
        sel = ({x["gene_symbol"]: x for x in
                csv.DictReader(open(out), delimiter="\t")}
               if r.returncode == 0 and os.path.exists(out) else {})
        check("--highlight-on marks a transcript on in that sample",
              sel.get("MSTRG.1", {}).get("highlight") == "1",
              f"rc={r.returncode}, {sel.get('MSTRG.1')}")
        check("--highlight-any is required as well, so a transcript on in "
              "only one sample is selected but not marked",
              sel.get("TE_INTRON", {}).get("highlight") == "",
              f"{sel.get('TE_INTRON')}")
        check("highlighting marks a subset and does not filter the selection",
              "TE_INTRON" in sel and "MSTRG.1" in sel, f"{sorted(sel)}")
        st = ({x["id"]: x for x in
               csv.DictReader(open(os.path.join(d, "stats.tsv")),
                              delimiter="\t")}
              if os.path.exists(os.path.join(d, "stats.tsv")) else {})
        check("the stats file carries each sample's own value, so you can "
              "see why", st and "tpm_Mut_1" in st["MSTRG.1"],
              f"{list(st.get('MSTRG.1', {}))[:8]}")
        check("an unknown --highlight sample is refused rather than ignored",
              subprocess.run(
                  [sys.executable, os.path.join(HERE, "select_abundance.py"),
                   "--matrix", os.path.join(EX, "counts_matrix.tsv"),
                   "--group", "WT=WT_1,WT_2", "--group", "Mut=Mut_1,Mut_2",
                   "--test", "Mut", "--reference", "WT", "--mode", "unique",
                   "--highlight-on", "NOT_A_SAMPLE",
                   "--out", os.path.join(d, "x.tsv")],
                  capture_output=True, text=True).returncode != 0)

    print(f"\n{len(ok)} passed, {len(fail)} failed")
    if fail:
        for f in fail:
            print(f"  FAILED: {f}")
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
