#!/usr/bin/env python3
"""One entry point: an assembled GTF plus TPMs in, ranked candidate tables out.

    python run_pipeline.py \
        --gtf           stringtie.gtf \
        --reference-gtf gencode.v4x.annotation.gtf.gz \
        --genome        GRCh38.primary_assembly.genome.fa.gz \
        --proteome      UP000005640_9606.fasta.gz \
        --tpm           tpm.tsv \
        --alleles       "HLA-A*02:01,HLA-B*07:02" \
        --out-dir       run1

It chains the three pieces of this package so you do not have to:

  1. novel_peptides.py  diffs your GTF against the reference annotation and
     emits peptides from novel splice junctions and from transcripts that
     overlap no reference gene, with their flanking context, after dropping
     anything found in the reference proteome or its six-frame translation.
     With --noncoding it also tiles ORFs from annotated non-coding
     transcripts, which are in the annotation and so belong to neither novel
     class, but have no annotated protein and so are reached by nothing else.
  2. this script tiles the reference proteome for the genes your TPM table
     says are expressed, giving the annotated candidates, also with flanks.
  3. rank_candidates.py scores all of them together and writes, for each of
     the two ranking modes, a full ranking plus top-N tables overall and one
     per candidate class.

Everything lands in --out-dir. The tables you probably want are

    top50_blindspot.tsv                     overall, MS-blind-spot ranking
    top50_blindspot_novel_junction.tsv
    top50_blindspot_novel_intergenic.tsv
    top50_blindspot_annotated.tsv
    top50_presence_*.tsv                    the same four, no MS penalty
    run_report.txt                          what was dropped and why

The two ranking modes answer different questions, and neither is a
probability:

    blindspot   term x (1 - p_detect) x expression_weight
                Peptides likely presented that mass spectrometry would miss.
                Use it to pick targets peptidomics could not have found.
    presence    term x expression_weight
                The same list with no penalty for being detectable. Use it
                when you want the best candidates full stop.

`term` is what stands for "can be presented at all". By default it is
MHCflurry's presentation score, which combines binding affinity with
C-terminal cleavage, so a perfect binder the proteasome will not liberate is
scored down. TAP transport is not modelled: it is the third independent step,
but no redistributable copy of the published matrix was available, and a
fabricated one would be worse than none. That matters most for the novel classes: a junction peptide or a
de novo ORF peptide has had no evolutionary selection for being processable.
See --binding-term in rank_candidates.py for the alternatives.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import os
import re
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
AA = set("ACDEFGHIKLMNPQRSTVWY")


def opener(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def read_tpm(path):
    """-> {gene_symbol: tpm}. Accepts any delimiter and common column names."""
    with opener(path) as fh:
        head = fh.readline()
    delim = "\t" if "\t" in head else ("," if "," in head else None)
    out = {}
    with opener(path) as fh:
        rdr = csv.DictReader(fh, delimiter=delim) if delim else None
        if rdr is None:
            sys.exit(f"{path}: could not tell the delimiter from the header")
        low = {k.strip().lower(): k for k in (rdr.fieldnames or [])}
        gcol = next((low[k] for k in ("gene_symbol", "gene", "gene_name",
                                      "symbol", "gene_id") if k in low), None)
        vcol = next((low[k] for k in ("tpm", "fpkm", "cpm", "expression",
                                      "abundance", "rpkm") if k in low), None)
        if not vcol:
            raw = next((low[k] for k in ("count", "counts", "read_count",
                                         "reads", "est_counts",
                                         "numreads", "expected_count")
                        if k in low), None)
            if raw:
                vcol = raw
                print(f"  WARNING: '{raw}' looks like raw read counts, not "
                      f"TPM. Counts are not comparable between genes of "
                      f"different length, and the abundance term treats the "
                      f"number as abundance, so a short gene will be ranked "
                      f"as if it were lowly expressed. Convert to TPM "
                      f"(counts / effective length, then scale to a million) "
                      f"before trusting the ranking. This matters most for "
                      f"lincRNAs, which are short.", file=sys.stderr)
        if not gcol or not vcol:
            sys.exit(f"{path}: need a gene column and a TPM column. "
                     f"Saw: {rdr.fieldnames}")
        for r in rdr:
            g = (r.get(gcol) or "").strip()
            try:
                v = float((r.get(vcol) or "").strip())
            except ValueError:
                continue
            if g:
                out[g] = max(v, out.get(g, 0.0))
    return out


def read_proteome(path):
    """-> {gene_symbol: longest protein sequence}"""
    seqs, name, buf = {}, None, []

    def flush():
        if name and buf:
            s = "".join(buf)
            if name not in seqs or len(s) > len(seqs[name]):
                seqs[name] = s
    with opener(path) as fh:
        for line in fh:
            if line.startswith(">"):
                flush()
                m = re.search(r"\bGN=(\S+)", line)
                name = m.group(1) if m else line[1:].split()[0]
                buf = []
            else:
                buf.append(line.strip())
        flush()
    return seqs


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--gtf", help="your assembled GTF (StringTie, Scallop, …)")
    ap.add_argument("--reference-gtf", help="GENCODE/Ensembl annotation GTF")
    ap.add_argument("--genome", help="genome FASTA matching both GTFs")
    ap.add_argument("--proteome", required=True,
                    help="reference proteome FASTA, UniProt style with GN= "
                         "in the headers. Used both for the annotated "
                         "candidates and for the reference check.")
    ap.add_argument("--tpm",
                    help="TSV/CSV with a gene column and a TPM column. Not "
                         "needed when --matrix and --group are given: the "
                         "selection step writes it.")
    ap.add_argument("--alleles", required=True,
                    help="comma-separated, MHCflurry nomenclature")
    ap.add_argument("--patient", default="", help="label for every row")
    ap.add_argument("--out-dir", default="run1",
                    help="directory for every output of this run (default "
                         "run1). Created if it does not exist.")
    ap.add_argument("--lengths", default="9",
                    help="peptide lengths to generate, comma-separated "
                         "(default 9). 8, 10 and 11 are scored but far less "
                         "well supported by the model's evidence.")
    ap.add_argument("--min-tpm", type=float, default=1.0,
                    help="ignore genes below this abundance (default 1.0). "
                         "Also the threshold for a transcript to count as ON "
                         "in group selection.")
    ap.add_argument("--top-genes", type=int, default=100,
                    help="how many of the most abundant annotated genes to "
                         "tile (default 100). Runtime is roughly linear in "
                         "this and the annotated class is by far the biggest, "
                         "so raise it deliberately.")
    ap.add_argument("--top", type=int, default=50,
                    help="rows per top-N table (default 50)")
    ap.add_argument("--sixframe-fasta",
                    help="nucleotide FASTA for the six-frame reference check. "
                         "Use the reference TRANSCRIPTOME, not the genome: "
                         "six frames of the whole genome contain every novel "
                         "peptide you are looking for, including the real "
                         "ones, so checking against it drops everything.")
    ap.add_argument("--build-sixframe", action="store_true",
                    help="build the transcript FASTA for the six-frame check "
                         "from --reference-gtf and --genome, instead of "
                         "supplying --sixframe-fasta. Written to the output "
                         "directory and reused if it is already there. A few "
                         "minutes on GRCh38; downloading the GENCODE "
                         "transcript FASTA is faster, but this guarantees it "
                         "matches the GTF you are diffing against.")
    ap.add_argument("--junction-coords", default="intron1",
                    choices=["intron1", "bed", "exon"],
                    help="coordinate convention of --known-junctions "
                         "(default intron1: STAR, regtools and GTEx). The "
                         "run prints what fraction of reference junctions "
                         "your file covers; if that is low, this is wrong.")
    ap.add_argument("--known-junctions",
                    help="junctions seen in normal tissue, to subtract. "
                         "Without this the novel-junction class is novel "
                         "versus the annotation, not tumour-specific.")
    ap.add_argument("--noncoding", action="store_true",
                    help="also tile ORFs from annotated non-coding "
                         "transcripts (lincRNA, antisense, retained intron, "
                         "pseudogene …). These are in the reference "
                         "annotation, so no other class reaches them, and "
                         "they have no annotated protein. Restricted to the "
                         "genes in your --tpm table unless you override it, "
                         "because tiling every lincRNA in GENCODE is tens of "
                         "millions of peptides.")
    ap.add_argument("--noncoding-genes",
                    help="gene symbols to restrict the non-coding class to "
                         "(default: the genes in --tpm)")
    ap.add_argument("--noncoding-biotypes",
                    help="comma-separated transcript biotypes for the "
                         "non-coding class. Default: lincRNA, antisense, "
                         "retained_intron, processed_transcript and the "
                         "pseudogene classes.")
    ap.add_argument("--no-novel", action="store_true",
                    help="skip the novel classes entirely: no GTF diff, no "
                         "junction and no intergenic candidates.")
    ap.add_argument("--no-annotated", action="store_true",
                    help="skip tiling the reference proteome, so only the "
                         "novel and non-coding classes are produced.")
    ap.add_argument("--no-intergenic", action="store_true",
                    help="keep the novel-junction class but drop the "
                         "intergenic one.")
    ap.add_argument("--in-frame-only", action="store_true",
                    help="keep only junction peptides whose frame agrees "
                         "with the reference CDS (frame_support = "
                         "reference_cds), dropping frameshift junctions.")
    ap.add_argument("--min-orf-aa", type=int, default=20,
                    help="shortest de novo ORF, in amino acids, that the "
                         "intergenic and non-coding classes will tile "
                         "(default 20).")
    ap.add_argument("--binding-term", default="presentation",
                    choices=["p_bind", "presentation", "composite"],
                    help="what stands for 'can be presented at all'. "
                         "presentation (default): MHCflurry's presentation "
                         "score, affinity with C-terminal cleavage already "
                         "folded in. p_bind: binding affinity alone. "
                         "composite: affinity and a separate cleavage score, "
                         "blended by --weights.")
    ap.add_argument("--weights", default="0.77,0.23",
                    help="MHC and cleavage weights for "
                         "--binding-term composite")
    ap.add_argument("--expression-cap", default="none",
                    help="TPM at which the abundance term saturates. "
                         "Default 'none': keep the whole range, normalised by "
                         "the highest TPM in --tpm, which is a property of "
                         "that table and so the same in every run against it. "
                         "Give a positive number to reinstate a ceiling.")
    sel = ap.add_argument_group(
        "selecting transcripts by group (optional)",
        "Instead of tiling everything abundant, tile what is abundant in one "
        "group and not the other. Give --matrix and two --group, and --tpm "
        "is produced from them.")
    sel.add_argument("--matrix",
                     help="abundance matrix, one row per gene or transcript "
                          "and one column per sample. Replaces --tpm.")
    sel.add_argument("--group", action="append", metavar="NAME=s1,s2",
                     help="a sample group, e.g. --group Mut=sampleD,sampleE. "
                          "Give it twice. Names must match the matrix header.")
    sel.add_argument("--test", help="the group to select IN, e.g. Mut")
    sel.add_argument("--reference", help="the group to select AGAINST, e.g. WT")
    sel.add_argument("--selection",
                     choices=("differential", "unique", "either"),
                     default="differential",
                     help="differential: higher in --test by --min-log2fc. "
                          "unique: on in --test and off in --reference. "
                          "either: the union.")
    sel.add_argument("--min-log2fc", type=float, default=1.0,
                     help="differential mode: smallest log2(test/reference) "
                          "that counts (default 1.0, a doubling).")
    sel.add_argument("--max-off-tpm", type=float, default=0.5,
                     help="unique mode: a transcript counts as OFF in the "
                          "reference only if every reference sample is at or "
                          "below this (default 0.5).")
    sel.add_argument("--min-group-samples", type=int, default=0,
                     help="unique mode: how many --test samples must be on. "
                          "Default all of them.")
    sel.add_argument("--pseudocount", type=float, default=1.0,
                     help="added to both group means before the ratio, so a "
                          "zero denominator cannot give an infinite fold "
                          "change (default 1.0 TPM). Raise it to be more "
                          "conservative about low-abundance transcripts.")
    gen = ap.add_argument_group("antigen generation terms (optional)")
    gen.add_argument("--processing-terms", action="store_true",
                     help="annotate candidates with the antigen-generation "
                          "columns before ranking: proteasomal cleavage, "
                          "signal-peptide origin and ERAP1 trimming. Implied "
                          "by any of the four options below.")
    gen.add_argument("--netcleave-repo",
                     help="path to your own NetCleave checkout, for the "
                          "cleavage score. Not bundled: the paper states "
                          "the code is open source but names no licence and "
                          "the repository has no LICENSE file, so you supply "
                          "it rather than having it redistributed to you.")
    gen.add_argument("--uniprot-signal",
                     default=os.path.join(HERE, "processing", "up_sig.tsv.gz"),
                     help="UniProt signal-peptide and transmembrane "
                          "annotation (bundled)")
    gen.add_argument("--signalp",
                     help="SignalP 6.0 prediction_results.txt, for ORFs that "
                          "are not in UniProt: the novel and non-coding "
                          "classes. Without it those rows have no "
                          "signal-peptide call and keep the cleavage "
                          "constraint on.")
    gen.add_argument("--erap1",
                     help="TSV of patient, rs30187, rs27044. Without it the "
                          "population-average activity is used for everyone.")
    gen.add_argument("--orf-proteins",
                     help="FASTA of de novo ORF proteins keyed by orf_id, for "
                          "placing a signal-peptide call inside the ORF. "
                          "Defaults to the novel_orfs.faa this run writes, so "
                          "you only need it when you bring your own.")
    gen.add_argument("--no-signal-prediction", action="store_true",
                     help="do not predict signal peptides for the de novo "
                          "ORFs. Those rows then keep the cleavage "
                          "constraint, which is the conservative direction.")
    gen.add_argument("--signal-threshold", type=float, default=0.9,
                     help="probability above which the bundled model calls a "
                          "signal peptide. Default 0.9 because a positive "
                          "call lifts the cleavage constraint and so pushes "
                          "a row up the ranking: a false positive costs more "
                          "than a miss.")
    gen.add_argument("--proteasmm",
                     default=os.path.join(HERE, "processing", "data",
                                          "proteasmm.json"),
                     help="ProteaSMM matrices (bundled). Gives the matched "
                          "constitutive / immunoproteasome digest pair and "
                          "their difference. Needs no download, so the "
                          "generation step runs by default.")
    gen.add_argument("--no-proteasmm", action="store_true",
                     help="skip the ProteaSMM pair.")
    gen.add_argument("--no-processing-terms", action="store_true",
                     help="skip the antigen-generation step entirely.")
    ap.add_argument("--expression-denominator", default="",
                    help="with --expression-cap none, the TPM that "
                         "normalises the abundance term. Default: the highest "
                         "TPM in --tpm, which is a property of your "
                         "expression table and so identical in every run "
                         "against it. Give a number to fix it across "
                         "different tables too.")
    ap.add_argument("--ensemble-only", action="store_true",
                    help="write only the logistic+CNN ensemble tables, "
                         "skipping the logistic-only (_noseqnet) copies.")
    ap.add_argument("--flank-width", type=int, default=8,
                    help="residues of flanking context emitted either side of "
                         "a peptide, for the cleavage models (default 8). A "
                         "peptide with only one flank known is scored without "
                         "flanks, because a half-known flank inflates the "
                         "processing score as badly as an empty one.")
    a = ap.parse_args()

    os.makedirs(a.out_dir, exist_ok=True)
    lengths = sorted({int(x) for x in a.lengths.split(",")})
    log = lambda *m: print(*m, file=sys.stderr)
    parts = []

    # ---- 0a. select which transcripts are worth tiling --------------------
    # Before any peptide exists. Selecting afterwards would score peptides
    # from transcripts that were never of interest and then throw the work
    # away, and the abundance denominator would be taken over all of them.
    selection = {}
    if a.matrix or a.group:
        if not (a.matrix and a.group):
            sys.exit("--matrix and --group go together: give the matrix and "
                     "at least two --group NAME=sample,sample")
        if a.tpm:
            sys.exit("give either --tpm or --matrix, not both: with --matrix "
                     "the abundance table is produced by the selection step")
        log("=== step 0a: selecting transcripts by group ===")
        selected = os.path.join(a.out_dir, "selected_abundance.tsv")
        scmd = [sys.executable, os.path.join(HERE, "select_abundance.py"),
                "--matrix", a.matrix, "--mode", a.selection,
                "--min-log2fc", str(a.min_log2fc),
                "--max-off-tpm", str(a.max_off_tpm),
                "--min-tpm", str(a.min_tpm),
                "--pseudocount", str(a.pseudocount),
                "--min-samples", str(a.min_group_samples),
                "--out", selected,
                "--stats", os.path.join(a.out_dir, "selection_stats.tsv"),
                "--report", os.path.join(a.out_dir, "selection_report.txt")]
        for g in a.group:
            scmd += ["--group", g]
        if a.test:
            scmd += ["--test", a.test]
        if a.reference:
            scmd += ["--reference", a.reference]
        subprocess.run(scmd, check=True)
        a.tpm = selected
        with open(selected) as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                selection[r["gene_symbol"]] = (r.get("selection", ""),
                                               r.get("log2fc", ""))
        log(f"  the abundance table is now {selected}, so --min-tpm and the "
            f"abundance weighting apply to the selected transcripts only")
    elif not a.tpm:
        sys.exit("give --tpm, or --matrix with two --group")

    # Read the abundance table up front, whatever the run does with it later.
    # It is the input most likely to be wrong in a way that changes every
    # ranking, and the raw-counts warning has to reach a run that skips the
    # annotated class.
    tpm = read_tpm(a.tpm)
    log(f"{len(tpm):,} genes in {a.tpm}")
    if not tpm:
        sys.exit(f"{a.tpm}: no usable rows")

    # ---- 1. novel: junctions and intergenic ORFs -------------------------
    if not a.no_novel:
        for need in ("reference_gtf", "genome"):
            if not getattr(a, need):
                sys.exit(f"--{need.replace('_', '-')} is required unless you "
                         f"pass --no-novel")
        # With --noncoding and no assembly of your own, the reference stands
        # in for both sides of the diff: it has no novel junctions against
        # itself, which is correct, and the non-coding class is read off the
        # annotation anyway. That is the lincRNA-counts-only case.
        if not a.gtf:
            if not a.noncoding:
                sys.exit("--gtf is required unless you pass --no-novel, or "
                         "--noncoding to work from the reference annotation "
                         "alone")
            log("no --gtf: working from the reference annotation alone, so "
                "the novel-junction and intergenic classes are empty and only "
                "the non-coding class is produced")
            a.gtf = a.reference_gtf
            a.no_intergenic = True
        if a.build_sixframe:
            if a.sixframe_fasta:
                sys.exit("give either --build-sixframe or --sixframe-fasta, "
                         "not both")
            built = os.path.join(a.out_dir, "reference_transcripts.fa.gz")
            if os.path.exists(built):
                log(f"\nreusing {built}")
            else:
                log("\n=== step 0: building the transcript FASTA ===")
                subprocess.run(
                    [sys.executable, os.path.join(HERE, "make_transcriptome.py"),
                     "--reference-gtf", a.reference_gtf,
                     "--genome", a.genome, "--out", built], check=True)
            a.sixframe_fasta = built

        nov = os.path.join(a.out_dir, "candidates_novel.tsv")
        orf_fa = os.path.join(a.out_dir, "novel_orfs.faa")
        cmd = [sys.executable, os.path.join(HERE, "novel_peptides.py"),
               "--gtf", a.gtf, "--reference-gtf", a.reference_gtf,
               "--genome", a.genome, "--proteome", a.proteome,
               "--lengths", a.lengths, "--alleles", a.alleles,
               "--expression", a.tpm, "--patient", a.patient,
               "--min-orf-aa", str(a.min_orf_aa),
               "--flank-width", str(a.flank_width),
               "--out", nov,
               "--orf-fasta", orf_fa,
               "--report", os.path.join(a.out_dir, "novel_report.txt")]
        cmd += (["--reference-check", "sixframe",
                 "--sixframe-fasta", a.sixframe_fasta]
                if a.sixframe_fasta else ["--reference-check", "proteome"])
        if a.known_junctions:
            cmd += ["--known-junctions", a.known_junctions,
                    "--junction-coords", a.junction_coords]
        if a.no_intergenic:
            cmd.append("--no-intergenic")
        if a.noncoding:
            cmd += ["--noncoding", "--noncoding-genes",
                    a.noncoding_genes or a.tpm]
            if a.noncoding_biotypes:
                cmd += ["--noncoding-biotypes", a.noncoding_biotypes]
        if a.in_frame_only:
            cmd.append("--in-frame-only")
        log("\n=== step 1: novel transcription ===")
        # A run that finds no novel candidates is a result, not a crash: the
        # annotated class can still be scored, and killing the whole pipeline
        # because one class came back empty would lose that.
        rc = subprocess.run(cmd).returncode
        if rc == 0 and os.path.exists(nov):
            parts.append(nov)
        elif a.no_annotated:
            sys.exit("the novel classes produced nothing and --no-annotated "
                     "leaves nothing else to score. See the messages above.")
        else:
            log("  the novel classes produced nothing; continuing with the "
                "annotated class alone. If you expected novel candidates, "
                "read the messages above before using this run.")
        if not a.sixframe_fasta:
            log("  NOTE: no --sixframe-fasta, so the reference check was "
                "against the proteome only. A novel peptide can still exist "
                "in an unannotated frame of a reference transcript.")

    # ---- 2. annotated candidates from the expressed proteome -------------
    if not a.no_annotated:
        log("\n=== step 2: annotated candidates ===")
        prot = read_proteome(a.proteome)
        log(f"  {len(prot):,} proteins in the proteome")
        genes = sorted((g for g, v in tpm.items()
                        if v >= a.min_tpm and g in prot),
                       key=lambda g: -tpm[g])[:a.top_genes]
        log(f"  tiling {len(genes):,} genes at or above {a.min_tpm} TPM")
        ann = os.path.join(a.out_dir, "candidates_annotated.tsv")
        n = 0
        with open(ann, "w", newline="") as fh:
            w = csv.writer(fh, delimiter="\t")
            w.writerow(["patient", "peptide", "hla_allele", "gene", "tpm",
                        "origin", "transcript", "n_flank", "c_flank"])
            for g in genes:
                s = prot[g]
                for L in lengths:
                    for i in range(0, len(s) - L + 1):
                        pep = s[i:i + L]
                        if set(pep) - AA:
                            continue
                        w.writerow([a.patient, pep, a.alleles, g, tpm[g],
                                    "annotated", "",
                                    s[max(0, i - a.flank_width):i],
                                    s[i + L:i + L + a.flank_width]])
                        n += 1
        log(f"  wrote {ann} ({n:,} peptides)")
        parts.append(ann)

    if not parts:
        sys.exit("nothing to do: both --no-novel and --no-annotated were given")

    # ---- 2.5 antigen generation terms ------------------------------------
    # Annotates the CANDIDATE table, before ranking, so the cleavage score and
    # the signal-peptide call can feed the presentability term rather than
    # arriving as inert columns after the ordering is already fixed.
    smm = "" if a.no_proteasmm else (a.proteasmm or "")
    if smm and not os.path.exists(smm):
        sys.exit(f"--proteasmm matrices not found: {smm}")
    want_proc = (not a.no_processing_terms) and (
        a.processing_terms or a.netcleave_repo or a.signalp or a.erap1 or smm)

    # ---- 3. one table, one ranking run -----------------------------------
    allc = os.path.join(a.out_dir, "candidates_all.tsv")
    fields = ["patient", "peptide", "hla_allele", "gene", "tpm", "origin",
              "transcript", "chrom", "junction", "strand", "frame",
              "frame_support", "biotype", "n_flank", "c_flank",
              "junction_offset_in_peptide", "orf_id"]
    if selection:
        fields += ["selection", "log2fc"]
    total, perclass, dropped = 0, {}, {}
    with open(allc, "w", newline="") as fh:
        w = csv.DictWriter(fh, delimiter="\t", fieldnames=fields,
                           extrasaction="ignore")
        w.writeheader()
        for p in parts:
            for r in csv.DictReader(open(p), delimiter="\t"):
                row = {k: r.get(k, "") for k in fields}
                if selection:
                    # The novel classes come from the GTF diff, not from the
                    # abundance table, so without this a junction in an
                    # unselected gene would survive with no TPM and sink to
                    # the bottom unranked instead of being excluded.
                    g = r.get("gene", "")
                    if g not in selection:
                        dropped[r.get("origin", "")] = dropped.get(
                            r.get("origin", ""), 0) + 1
                        continue
                    row["selection"], row["log2fc"] = selection[g]
                w.writerow(row)
                total += 1
                perclass[r.get("origin", "")] = perclass.get(
                    r.get("origin", ""), 0) + 1
    if want_proc:
        log("\n=== step 2.5: antigen generation terms ===")
        fa_known = os.path.join(a.out_dir, "novel_orfs.faa")
        if (a.signalp and not a.orf_proteins
                and os.path.exists(fa_known) and os.path.getsize(fa_known)):
            # Their prediction, our sequences: without the sequences the call
            # cannot be placed and the row silently stays mature.
            a.orf_proteins = fa_known
        if not a.signalp and not a.no_signal_prediction:
            fa = os.path.join(a.out_dir, "novel_orfs.faa")
            if os.path.exists(fa) and os.path.getsize(fa):
                sp_out = os.path.join(a.out_dir, "novel_orfs_sp.txt")
                spdir = os.path.join(HERE, "processing", "signalp_free")
                subprocess.run(
                    [sys.executable, os.path.join(spdir, "sp_predict.py"),
                     "--fasta", fa, "--out", sp_out,
                     "--threshold", str(a.signal_threshold)], check=True)
                a.signalp = sp_out
                a.orf_proteins = fa
                log("  signal peptides on the de novo ORFs predicted with the "
                    "bundled licence-free model, not SignalP 6.0. See "
                    "processing/signalp_free/README.md for what it gets "
                    "wrong; pass --signalp to use real SignalP output "
                    "instead, or --no-signal-prediction to skip.")
        ann = os.path.join(a.out_dir, "candidates_with_generation.tsv")
        pcmd = [sys.executable,
                os.path.join(HERE, "processing", "annotate_processing.py"),
                "--input", allc, "--out", ann,
                "--proteome", a.proteome]
        for flag, val in (("--netcleave-repo", a.netcleave_repo),
                          ("--uniprot-signal", a.uniprot_signal),
                          ("--signalp", a.signalp), ("--erap1", a.erap1),
                          ("--orf-proteins", a.orf_proteins),
                          ("--proteasmm", smm)):
            if val:
                pcmd += [flag, val]
        subprocess.run(pcmd, check=True)
        allc = ann
        if not a.netcleave_repo:
            log("  no --netcleave-repo, so proc_netcleave is empty and the "
                "cleavage term still comes from MHCflurry")
        if smm:
            log("  ProteaSMM gives proteasmm_const, proteasmm_immuno and "
                "their difference. These are unbounded regression scores, "
                "reported for the contrast, not folded into the score.")
        else:
            log("  ProteaSMM skipped, so there is no constitutive-versus-"
                "immunoproteasome contrast in this run")

    if dropped:
        log(f"  {sum(dropped.values()):,} candidates dropped: their gene was "
            f"not selected by the {a.selection} rule "
            + ", ".join(f"{k or '(unlabelled)'} {v:,}"
                        for k, v in sorted(dropped.items())))
        if not total:
            sys.exit("every candidate came from an unselected gene, so there "
                     "is nothing to rank. Check that the gene names in "
                     "--matrix match those in --gtf and --proteome, then "
                     "loosen the selection thresholds.")

    log(f"\n=== step 3: scoring and ranking {total:,} candidates ===")
    for k, v in sorted(perclass.items()):
        log(f"  {k or '(unlabelled)'}: {v:,}")

    cmd = [sys.executable, os.path.join(HERE, "rank_candidates.py"),
           "--input", allc, "--out-dir", a.out_dir,
           "--binding-term", a.binding_term, "--top", str(a.top),
           "--expression-cap", str(a.expression_cap)]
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
        # From the whole expression table, not from the candidates: the same
        # gene must score the same in every run against this table.
        den = (a.expression_denominator.strip()
               or repr(max(tpm.values()) if tpm else 1.0))
        cmd += ["--expression-denominator", den]
        log(f"abundance normalised by {float(den):,.1f} TPM "
            f"({'fixed' if a.expression_denominator.strip() else 'highest in ' + a.tpm})")
    if a.binding_term == "composite":
        cmd += ["--weights", a.weights]
    if want_proc:
        cmd.append("--honour-cterm-constraint")
        if a.netcleave_repo:
            cmd += ["--cleavage-source", "netcleave"]
    if a.ensemble_only:
        cmd.append("--ensemble-only")
    subprocess.run(cmd, check=True)

    man = os.path.join(a.out_dir, "MANIFEST.txt")
    with open(man, "w") as fh:
        fh.write("inputs\n")
        for k in ("gtf", "reference_gtf", "genome", "proteome", "matrix",
                  "tpm", "sixframe_fasta", "known_junctions"):
            fh.write(f"  {k}: {getattr(a, k) or '(none)'}\n")
        if selection:
            fh.write(f"  groups: {', '.join(a.group)}\n")
            fh.write(f"  selected in: {a.test or '(second group)'} against "
                     f"{a.reference or '(first group)'}\n")
            fh.write(f"  selection mode: {a.selection}\n")
        fh.write(f"  alleles: {a.alleles}\n  lengths: {a.lengths}\n")
        fh.write(f"  binding term: {a.binding_term}\n")
        fh.write(f"  abundance cap: {a.expression_cap}\n")
        fh.write(f"  abundance denominator: "
                 f"{a.expression_denominator.strip() or ('max of ' + a.tpm)}\n")
        fh.write("\ncandidates\n")
        for k, v in sorted(perclass.items()):
            fh.write(f"  {k or '(unlabelled)'}: {v:,}\n")
        fh.write(f"  total: {total:,}\n")
        fh.write("\ncaveats that apply to every table here\n")
        if not a.known_junctions:
            fh.write("  - novel junctions are novel versus the annotation, "
                     "NOT tumour-specific: no normals panel was given\n")
        if not a.sixframe_fasta:
            fh.write("  - the reference check was against the proteome only, "
                     "not six-frame translations\n")
        fh.write("  - intergenic and non-coding ORFs are hypotheses; "
                 "nothing here shows they are translated\n")
        if want_proc and smm:
            fh.write("  - proteasmm_const / proteasmm_immuno are reported, "
                     "not folded into the score, and are unbounded "
                     "regression outputs rather than probabilities\n")
            fh.write("  - cite Tenzer et al., Cell Mol Life Sci "
                     "2005;62:1025 for the ProteaSMM matrices, via epytope "
                     "(BSD-3)\n")
            fh.write("  - the difference between the two matrices is a "
                     "tendency, NOT an isolation of proteasome form: both "
                     "training sets share one constitutive-proteasome "
                     "digest, and -i outscores -c even on constitutive test "
                     "sets. A high proteasmm_immuno is not evidence that a "
                     "peptide requires the immunoproteasome\n")
        elif want_proc:
            fh.write("  - no constitutive-versus-immunoproteasome contrast "
                     "in this run (--no-proteasmm)\n")
        if selection:
            fh.write(f"  - only transcripts selected by the {a.selection} "
                     f"rule were tiled, so a peptide absent from these "
                     f"tables may simply come from a transcript that was not "
                     f"selected. See selection_stats.tsv\n")
            fh.write("  - selection used effect size and presence/absence, "
                     "not a corrected statistical test\n")
        fh.write("  - neither ranking is a probability, and neither "
                 "predicts immunogenicity\n")
    log(f"wrote {man}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
