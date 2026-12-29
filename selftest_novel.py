#!/usr/bin/env python3
"""Self-test for the novel-transcription half of this package.

    python selftest_novel.py

Builds a synthetic genome, a reference annotation and an "assembled" GTF whose
answers are known by construction, runs novel_peptides.py and
make_transcriptome.py over them, and checks that what comes out is what has to
come out, including the junction coordinate conventions. No network, no genome
download, about a second. It does NOT touch MHCflurry, so it tells you the
junction calling, frame handling, flanking context and reference check are
intact; it says nothing about the scoring model.

The fixture:

  chrT, 5.5 kb. Gene G1 has three exons at 1001-1150, 1501-1650, 2001-2150,
  all coding, all in frame, and a reference transcript using all three. The
  assembled GTF adds a transcript that skips exon 2, which is a novel junction
  (1150, 2001), and a single-exon transcript at 5001-5300 that overlaps no
  reference gene, which is the unannotated case. Into its ORF are
  planted two 9mers: one that also occurs in the reference protein, and one
  that occurs only in frame +3 of the reference transcript, a frame nothing
  translates in vivo. Both have to be dropped, by the proteome check and the
  six-frame check respectively.
"""
from __future__ import annotations

import csv
import importlib.util
import os
import random
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
AA20 = "ACDEFGHIKLMNPQRSTVWY"


def load_module():
    spec = importlib.util.spec_from_file_location(
        "novel_peptides", os.path.join(HERE, "novel_peptides.py"))
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def build(d, np_):
    back = {}
    for c, aa in np_.CODONS.items():
        back.setdefault(aa, c)
    nt = lambda p: "".join(back[x] for x in p)
    random.seed(11)
    rp = lambda n: "".join(random.choice(AA20) for _ in range(n))
    filler = lambda n: "".join(random.choice("ACGT") for _ in range(n))

    e1p, e2p, e3p = "M" + rp(49), rp(50), rp(50)
    refprot = e1p + e2p + e3p
    novelprot = e1p + e3p
    ref_tx_nt = nt(e1p) + nt(e2p) + nt(e3p)

    plant_ref = refprot[70:79]
    f3 = np_.translate(ref_tx_nt[2:])
    plant_6f = next(f3[i:i + 9] for i in range(len(f3) - 8)
                    if set(f3[i:i + 9]) <= set(AA20)
                    and f3[i:i + 9] not in refprot)
    igp = "M" + rp(15) + plant_ref + rp(15) + plant_6f + rp(15)

    g = [filler(1000), nt(e1p), filler(350), nt(e2p), filler(350), nt(e3p)]
    assert sum(map(len, g)) == 2150
    ig = nt(igp)
    g += [filler(5000 - 2150), ig, filler(5500 - 5000 - len(ig))]
    genome = "".join(g)

    w = lambda n, s: open(os.path.join(d, n), "w").write(s)
    w("genome.fa", ">chrT\n" + "\n".join(genome[i:i + 60]
                                         for i in range(0, len(genome), 60)) + "\n")

    def line(s, e, tid, gid, feat="exon"):
        return (f'chrT\ttest\t{feat}\t{s}\t{e}\t.\t+\t0\tgene_id "{gid}"; '
                f'transcript_id "{tid}"; gene_name "{gid}";\n')
    ex = [(1001, 1150), (1501, 1650), (2001, 2150)]
    w("reference.gtf", "".join(line(s, e, "REF_T1", "G1") for s, e in ex)
                       + "".join(line(s, e, "REF_T1", "G1", "CDS") for s, e in ex))
    w("assembled.gtf",
      "".join(line(s, e, "NOVEL_T1", "G1") for s, e in [ex[0], ex[2]])
      + "".join(line(s, e, "REF_T1", "G1") for s, e in ex)
      + line(5001, 5300, "INTER_T1", "MSTRG.9"))
    # an annotated lincRNA: in the reference, so neither novel class reaches
    # it, and with no protein in the proteome, so the annotated class does not
    # either. Only --noncoding gets to it.
    linc = "".join(
        line(st, en, "LINC_T1", "LINC01234").rstrip("\n").replace(
            'gene_name "LINC01234";',
            'gene_name "LINC01234"; gene_type "lincRNA";') + "\n"
        for st, en in [(4001, 4150), (4301, 4450)])
    open(os.path.join(d, "reference_linc.gtf"), "w").write(
        open(os.path.join(d, "reference.gtf")).read() + linc)
    open(os.path.join(d, "linc_genes.tsv"), "w").write(
        "gene_symbol\ttpm\nLINC01234\t18.5\n")
    w("ref_proteome.fa", ">sp|P00001|G1_HUMAN test GN=G1\n" + refprot + "\n")
    w("ref_transcripts.fa", ">REF_T1\n" + ref_tx_nt + "\n")
    w("expr.tsv", "gene_symbol\ttpm\nG1\t42.0\nMSTRG.9\t7.5\n")
    return {"refprot": refprot, "novelprot": novelprot,
            "plant_ref": plant_ref, "plant_6f": plant_6f,
            "ref_tx_nt": ref_tx_nt}


AA_OK = "ACDEFGHIKLMNPQRSTVWY*"


def main():
    np_ = load_module()
    ok, fail = [], []

    def check(name, cond, detail=""):
        (ok if cond else fail).append(name)
        print(f"  {'PASS' if cond else 'FAIL'}  {name}"
              + (f"   {detail}" if detail and not cond else ""))

    with tempfile.TemporaryDirectory() as d:
        truth = build(d, np_)
        out = os.path.join(d, "cand.tsv")
        p = os.path.join(d, "")
        r = subprocess.run(
            [sys.executable, os.path.join(HERE, "novel_peptides.py"),
             "--gtf", p + "assembled.gtf", "--reference-gtf", p + "reference.gtf",
             "--genome", p + "genome.fa", "--lengths", "9",
             "--alleles", "HLA-A*02:01", "--expression", p + "expr.tsv",
             "--patient", "TEST", "--reference-check", "sixframe",
             "--six-frame",
             "--proteome", p + "ref_proteome.fa",
             "--sixframe-fasta", p + "ref_transcripts.fa",
             "--out", out, "--orf-fasta", p + "orfs.faa",
             "--report", p + "rep.txt"],
            capture_output=True, text=True)
        if r.returncode != 0:
            print(r.stdout); print(r.stderr)
            sys.exit("novel_peptides.py exited non-zero")
        rows = list(csv.DictReader(open(out), delimiter="\t"))
        err = r.stderr
        peps = {x["peptide"] for x in rows}
        jr = [x for x in rows if x["origin"] == "novel_junction"]
        ir = [x for x in rows if x["origin"] == "unannotated"]
        novelprot = truth["novelprot"]
        inframe = sorted({x["peptide"] for x in jr
                          if x["frame_support"] == "reference_cds"})

        # ---- the ORF FASTA a signal-peptide predictor needs --------------
        recs, name = {}, None
        for line in open(p + "orfs.faa"):
            line = line.strip()
            if line.startswith(">"):
                name = line[1:]; recs[name] = ""
            elif name:
                recs[name] += line
        ids = {x["orf_id"] for x in rows if x.get("orf_id")}
        check("an ORF FASTA is written for the de novo classes", bool(recs),
              f"{len(recs)} records")
        check("every candidate's orf_id has a sequence in the FASTA",
              bool(ids) and ids <= set(recs),
              f"{len(ids - set(recs))} orf_ids without a sequence")
        check("the FASTA is keyed per ORF, not per transcript",
              len(recs) > len({i.split("|")[0] for i in recs}),
              f"{len(recs)} records, "
              f"{len({i.split('|')[0] for i in recs})} transcripts")
        bad = [n for n, sq in recs.items() if not sq or set(sq) - set(AA_OK)]
        check("ORF sequences are protein, non-empty and unambiguous",
              not bad, str(bad[:3]))
        check("each de novo peptide is a substring of its own ORF",
              all(x["peptide"] in recs[x["orf_id"]] for x in rows
                  if x.get("orf_id") and x["orf_id"] in recs))
        check("annotated and junction rows carry no orf_id",
              all(not x.get("orf_id") for x in rows
                  if x["origin"] in ("annotated", "novel_junction")))

        # ---- the signal-peptide gate reaches a de novo ORF ---------------
        try:
            import subprocess as _s
            spdir = os.path.join(HERE, "processing", "signalp_free")
            gchk = os.path.join(d, "orf_gate.tsv")
            _s.run([sys.executable,
                    os.path.join(HERE, "processing", "annotate_processing.py"),
                    "--input", os.path.join(spdir, "orf_in.tsv"),
                    "--out", gchk,
                    "--signalp", os.path.join(spdir, "orf_sp.txt"),
                    "--orf-proteins", os.path.join(spdir, "orfs.faa")],
                   check=True, stdout=_s.DEVNULL, stderr=_s.DEVNULL)
            g = list(csv.DictReader(open(gchk), delimiter="\t"))
            got = [(x["sp_region_origin"], x["cterm_constraint_applies"])
                   for x in g]
            check("an orf_id resolves a signal-peptide call",
                  all(x["signal_peptide_source"] == "signalp" for x in g),
                  str({x["signal_peptide_source"] for x in g}))
            check("signal / straddle / mature give constraint 0 / 1 / 1",
                  got == [("signal", "0"), ("straddle", "1"),
                          ("mature", "1")], str(got))
            # without the sequences the call cannot be placed, and the
            # conservative direction is to leave the constraint on
            gchk2 = os.path.join(d, "orf_gate_noseq.tsv")
            _s.run([sys.executable,
                    os.path.join(HERE, "processing", "annotate_processing.py"),
                    "--input", os.path.join(spdir, "orf_in.tsv"),
                    "--out", gchk2,
                    "--signalp", os.path.join(spdir, "orf_sp.txt")],
                   check=True, stdout=_s.DEVNULL, stderr=_s.DEVNULL)
            g2 = list(csv.DictReader(open(gchk2), delimiter="\t"))
            check("without --orf-proteins no row loses the constraint",
                  all(x["cterm_constraint_applies"] == "1" for x in g2),
                  str([x["cterm_constraint_applies"] for x in g2]))
        except Exception as e:
            check("the ORF signal-peptide gate can be exercised", False,
                  repr(e))

        # ---- group selection: differential vs unique ---------------------
        try:
            import subprocess as _s2
            mat = os.path.join(d, "mat.tsv")
            with open(mat, "w") as fh:
                fh.write("gene_symbol\tA\tC\tD\tE\n")
                fh.write("FLAT\t20\t21\t20.5\t19.8\n")     # neither
                fh.write("UP\t12\t11\t30\t28\n")           # diff only
                fh.write("ONLYMUT\t0.1\t0.2\t7.5\t8.1\n")  # diff + unique
                fh.write("DOWN\t50\t48\t3\t2.5\n")         # neither
                fh.write("FAINT\t0\t0\t0.4\t0.3\n")        # off in both
            def sel(mode, **kw):
                o = os.path.join(d, f"sel_{mode}{kw.get('tag','')}.tsv")
                cmd = [sys.executable,
                       os.path.join(HERE, "select_abundance.py"),
                       "--matrix", mat, "--group", "WT=A,C",
                       "--group", "Mut=D,E", "--test", "Mut",
                       "--reference", "WT", "--mode", mode, "--out", o]
                for k, v in kw.items():
                    if k != "tag":
                        cmd += ["--" + k.replace("_", "-"), str(v)]
                r_ = _s2.run(cmd, capture_output=True, text=True)
                if r_.returncode != 0:
                    return None, r_.stderr
                return {x["gene_symbol"]: x for x in
                        csv.DictReader(open(o), delimiter="\t")}, r_.stderr
            dd, _ = sel("differential")
            uu, _ = sel("unique")
            ee, _ = sel("either")
            check("differential keeps a gene that is merely higher",
                  dd is not None and set(dd) == {"UP", "ONLYMUT"},
                  str(sorted(dd or [])))
            check("unique rejects a gene that is only higher",
                  uu is not None and set(uu) == {"ONLYMUT"},
                  str(sorted(uu or [])))
            check("either is the union of the two rules",
                  ee is not None and set(ee) == {"UP", "ONLYMUT"},
                  str(sorted(ee or [])))
            check("a gene lower in the test group is never selected",
                  all("DOWN" not in (x or {}) for x in (dd, uu, ee)))
            check("off in both groups is not unique",
                  uu is not None and "FAINT" not in uu)
            check("the abundance passed on is the test-group mean, not the "
                  "fold change",
                  dd is not None and abs(float(dd["UP"]["tpm"]) - 29.0) < 1e-6,
                  dd and dd["UP"]["tpm"])
            check("the rule each gene met is recorded",
                  ee is not None
                  and ee["ONLYMUT"]["selection"] == "differential+unique"
                  and ee["UP"]["selection"] == "differential",
                  str({k: v["selection"] for k, v in (ee or {}).items()}))
            # a threshold that selects nothing must fail loudly, because a
            # silent empty table would be scored as "no candidates found"
            none_, err_ = sel("differential", min_log2fc=99, tag="_strict")
            check("selecting nothing exits with an explanation",
                  none_ is None and "nothing passed" in err_, err_[:80])
            # an unknown sample name is a typo, not an empty group
            bad = _s2.run([sys.executable,
                           os.path.join(HERE, "select_abundance.py"),
                           "--matrix", mat, "--group", "WT=A,C",
                           "--group", "Mut=D,typo", "--out",
                           os.path.join(d, "bad.tsv")],
                          capture_output=True, text=True)
            check("a sample name not in the matrix is refused",
                  bad.returncode != 0 and "typo" in bad.stderr,
                  bad.stderr[:80])
            dup = _s2.run([sys.executable,
                           os.path.join(HERE, "select_abundance.py"),
                           "--matrix", mat, "--group", "WT=A,C",
                           "--group", "Mut=C,D", "--out",
                           os.path.join(d, "dup.tsv")],
                          capture_output=True, text=True)
            check("a sample in two groups is refused",
                  dup.returncode != 0, dup.stderr[:80])
        except Exception as e:
            check("group selection can be exercised", False, repr(e))

        print("checks")
        check("exactly one novel junction is called",
              "1 novel junctions in 1 transcripts" in err)
        check("the unannotated transcript is recognised",
              "1 transcripts overlap no reference exon" in err or
              "1 transcripts overlap no reference gene" in err,
              [l for l in err.splitlines() if "overlap no" in l][:1])
        check("both candidate classes are produced", bool(jr) and bool(ir))
        check("the reference CDS frame is recovered", len(inframe) == 8,
              f"got {len(inframe)}")
        check("every in-frame junction peptide straddles the junction",
              all(novelprot.find(x) != -1 and
                  novelprot.find(x) < 50 < novelprot.find(x) + 9
                  for x in inframe))
        check("no junction peptide starts exactly at the junction",
              novelprot[50:59] not in peps)
        check("no junction peptide occurs in the reference protein",
              not any(x["peptide"] in truth["refprot"] for x in jr))
        check("the proteome check drops a planted reference 9mer",
              truth["plant_ref"] not in peps)
        check("the six-frame check drops a planted off-frame 9mer",
              truth["plant_6f"] not in peps)
        check("alternative reading frames are kept and labelled",
              any(x["frame_support"] == "alt_frame" for x in jr))
        check("unannotated rows are labelled de_novo_orf",
              all(x["frame_support"] == "de_novo_orf" for x in ir))
        check("flanking context is recorded",
              sum(1 for x in rows if x["c_flank"]) > 0.9 * len(rows))
        check("flanks really are the neighbouring residues",
              all(novelprot.find(x["peptide"]) == -1 or
                  novelprot[novelprot.find(x["peptide"]) + 9:
                            novelprot.find(x["peptide"]) + 9 + len(x["c_flank"])]
                  == x["c_flank"] for x in jr))
        check("TPM is joined onto both classes",
              {x["tpm"] for x in rows} == {"42.0", "7.5"})
        check("the no-normals-panel warning is printed",
              "not TUMOUR-SPECIFIC" in err)

        # ---- make_transcriptome.py, both strands --------------------------
        def run(args):
            return subprocess.run([sys.executable] + args,
                                  capture_output=True, text=True)

        def read_fasta(fp):
            d, n = {}, None
            op = (__import__("gzip").open if fp.endswith(".gz") else open)
            for line in op(fp, "rt"):
                if line.startswith(">"):
                    n = line[1:].split()[0]
                    d[n] = ""
                else:
                    d[n] += line.strip()
            return d

        mt = os.path.join(HERE, "make_transcriptome.py")
        r2 = run([mt, "--reference-gtf", p + "reference.gtf",
                  "--genome", p + "genome.fa", "--out", p + "plus.fa"])
        plus = read_fasta(p + "plus.fa") if r2.returncode == 0 else {}
        check("the transcript FASTA builder runs", r2.returncode == 0,
              r2.stderr[-300:])
        check("it splices the reference transcript correctly",
              plus.get("REF_T1", "") == truth["ref_tx_nt"])

        minus = open(os.path.join(d, "reference.gtf")).read().replace(
            "\t.\t+\t", "\t.\t-\t")
        open(os.path.join(d, "minus.gtf"), "w").write(minus)
        r3 = run([mt, "--reference-gtf", p + "minus.gtf",
                  "--genome", p + "genome.fa", "--out", p + "minus.fa"])
        got = read_fasta(p + "minus.fa").get("REF_T1", "") if r3.returncode == 0 else ""
        want = truth["ref_tx_nt"].translate(
            str.maketrans("ACGT", "TGCA"))[::-1]
        check("a minus-strand transcript is reverse complemented", got == want)

        # ---- junction coordinate conventions -----------------------------
        open(os.path.join(d, "j_intron1.tsv"), "w").write(
            "chrT\t1151\t1500\nchrT\t1651\t2000\n")
        open(os.path.join(d, "j_bed.tsv"), "w").write(
            "chrT\t1150\t1500\nchrT\t1650\t2000\n")
        open(os.path.join(d, "j_all.tsv"), "w").write(
            "chrT\t1151\t1500\nchrT\t1651\t2000\nchrT\t1151\t2000\n")
        npy = os.path.join(HERE, "novel_peptides.py")
        base = [npy, "--gtf", p + "assembled.gtf",
                "--reference-gtf", p + "reference.gtf",
                "--genome", p + "genome.fa", "--alleles", "X",
                "--reference-check", "none", "--out", os.path.join(d, "x.tsv")]
        for name, conv in (("j_intron1", "intron1"), ("j_bed", "bed")):
            e = run(base + ["--known-junctions", p + name + ".tsv",
                            "--junction-coords", conv]).stderr
            check(f"--junction-coords {conv} maps onto reference junctions",
                  "(100.0%) are also in that file" in e)
        e = run(base + ["--known-junctions", p + "j_intron1.tsv",
                        "--junction-coords", "exon"]).stderr
        check("a wrong coordinate convention is caught and warned about",
              "(0.0%)" in e and "WARNING: that overlap is too low" in e)
        e = run(base + ["--known-junctions", p + "j_all.tsv"]).stderr
        check("a junction present in the normals panel is subtracted",
              "0 novel junctions" in e)

        # ---- the annotated non-coding class ------------------------------
        nc_out = os.path.join(d, "nc.tsv")
        r4 = run([npy, "--gtf", p + "reference_linc.gtf",
                  "--reference-gtf", p + "reference_linc.gtf",
                  "--genome", p + "genome.fa", "--alleles", "HLA-A*02:01",
                  "--expression", p + "linc_genes.tsv",
                  "--reference-check", "proteome",
                  "--proteome", p + "ref_proteome.fa",
                  "--noncoding", "--noncoding-genes", p + "linc_genes.tsv",
                  "--no-unannotated", "--min-orf-aa", "15",
                  "--out", nc_out])
        nc = (list(csv.DictReader(open(nc_out), delimiter="\t"))
              if r4.returncode == 0 else [])
        check("an annotated lincRNA yields peptides via --noncoding",
              bool(nc), r4.stderr[-300:])
        check("they are labelled noncoding_orf and carry the biotype",
              bool(nc) and all(x["origin"] == "noncoding_orf"
                               and x["biotype"] == "lincRNA" for x in nc))
        check("the lincRNA's abundance is joined on",
              bool(nc) and {x["tpm"] for x in nc} == {"18.5"})
        check("without --noncoding the same lincRNA yields nothing",
              "nothing to do" in run(
                  [npy, "--gtf", p + "reference_linc.gtf",
                   "--reference-gtf", p + "reference_linc.gtf",
                   "--genome", p + "genome.fa", "--alleles", "X",
                   "--reference-check", "none", "--no-unannotated",
                   "--out", os.path.join(d, "none.tsv")]).stderr)

    # ---- the abundance cap -------------------------------------------
    sys.path.insert(0, os.path.join(HERE, "tool"))
    try:
        from rareligand import score as sc
        capped = [sc.expression_weight(v, 100.0) for v in (0, 42, 100, 5000)]
        free = [sc.expression_weight_uncapped(v, 5000.0)
                for v in (0, 42, 100, 5000)]
        check("capped: 100 and 5000 TPM are indistinguishable",
              capped[2] == capped[3] == 1.0)
        check("uncapped: they are not", free[2] < free[3] == 1.0)
        check("both put 0 TPM at 0 and the top at 1",
              capped[0] == free[0] == 0.0 and capped[3] == free[3] == 1.0)
        check("uncapped is monotone in TPM",
              all(free[i] < free[i + 1] for i in range(3)))
        # the denominator must come from the expression table, so the same
        # gene scores the same whatever else was in the batch
        check("the same TPM gives the same weight under the same denominator",
              sc.expression_weight_uncapped(50, 20843.4)
              == sc.expression_weight_uncapped(50, 20843.4)
              != sc.expression_weight_uncapped(50, 500.0))
    except ImportError as e:
        check("the abundance cap can be exercised", False, str(e))

    # ---- the signal-peptide gate -------------------------------------
    try:
        import importlib.util as iu
        sp = iu.spec_from_file_location(
            "processing", os.path.join(HERE, "processing", "processing.py"))
        P = iu.module_from_spec(sp); sp.loader.exec_module(P)
        prot = "M" + "A" * 17 + "RGVFRRDAHKSEVAHRFKD"   # sp_end = 18
        origin = lambda pep, pro=prot: P.signal_peptide_origin(pep, pro, 18)[0]
        check("a peptide inside the signal peptide is called signal",
              origin(prot[4:13]) == "signal", origin(prot[4:13]))
        check("a peptide in the mature chain is called mature",
              origin(prot[20:29]) == "mature", origin(prot[20:29]))
        check("a peptide straddling the cleavage site is not called signal",
              origin(prot[14:23]) in ("straddle", "mature"),
              origin(prot[14:23]))
        check("no protein means unknown, never signal",
              origin("AAAAAAAAA", None) == "unknown")
    except (ImportError, FileNotFoundError, AttributeError) as e:
        check("the signal-peptide gate can be exercised", False, str(e))

    print(f"\n{len(ok)} passed, {len(fail)} failed")
    if fail:
        print("failed: " + ", ".join(fail))
    return 1 if fail else 0


if __name__ == "__main__":
    raise SystemExit(main())
