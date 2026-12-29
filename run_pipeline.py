#!/usr/bin/env python3
"""One entry point: an assembled GTF plus TPMs in, ranked novel candidates out.

    python run_pipeline.py \
        --gtf           stringtie.gtf \
        --reference-gtf gencode.v4x.annotation.gtf.gz \
        --genome        GRCh38.primary_assembly.genome.fa.gz \
        --proteome      UP000005640_9606.fasta.gz \
        --tpm           tpm.tsv \
        --vcf           sample1.vcf            # optional \
        --alleles       "HLA-A*02:01,HLA-B*07:02" \
        --build-sixframe \
        --out-dir       run1

The job is novel HLA ligand candidates: peptides the reference proteome does
not contain anywhere. Five classes, each a different way of being absent from
the reference:

    novel_junction    a splice junction in your GTF that the annotation does
                      not have, with the peptide spanning the join
    unannotated       an ORF in a transcript that overlaps no reference
                      EXON: intergenic, inside an intron, or a retained
                      intron. Transcription from anywhere the annotation
                      does not call exonic
    noncoding_orf     an ORF in an annotated non-coding transcript (lincRNA,
                      antisense, retained intron, pseudogene), which has no
                      annotated protein so nothing else reaches it
    novel_variant     a peptide spanning a somatic variant from --vcf:
                      substitution, in-frame indel, or the whole novel tail a
                      frameshift creates
    fusion            a peptide spanning a gene fusion from --fusions
                      (Arriba or STAR-Fusion). A GTF carries one chromosome
                      per transcript, so an interchromosomal fusion cannot be
                      written in one; a same-strand readthrough between
                      neighbours shows up in novel_junction already.

Every class is cross-referenced against the reference before it is scored:
first the reference proteome, then, with --sixframe-fasta or
--build-sixframe, a six-frame translation of the reference transcripts.
Anything found there is dropped, so a peptide that survives is not merely
unannotated, it is absent from every frame of the reference transcriptome.
That check is also what removes synonymous variants and reference-identical
windows from the variant class without any special case.

Pass none of the class flags and you get novel junctions and unannotated
ORFs, plus the variant class if you gave --vcf and the fusion class if you
gave --fusions. Pass any of --novel-junctions, --unannotated, --lincrna,
--noncoding, --novel-variant or --fusions and you get exactly those.
--ref-only is the opposite: ordinary peptides tiled from the reference
proteome for the expressed genes, and no novel class at all, as a baseline
to compare against.

Everything lands in --out-dir. The tables you probably want are

    top50_blindspot.tsv                     overall, MS-blind-spot ranking
    top50_blindspot_novel_junction.tsv
    top50_blindspot_unannotated.tsv
    top50_blindspot_novel_variant.tsv       … one per class present
    top50_presence_*.tsv                    the same, no MS penalty
    run_report.txt                          what was dropped and why
    MANIFEST.txt                            inputs, counts, caveats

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
fabricated one would be worse than none. That matters most here, because a
junction peptide, a de novo ORF peptide or a frameshift tail has had no
evolutionary selection for being processable.
See --binding-term in rank_candidates.py for the alternatives.

Nothing here predicts immunogenicity.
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
# Kept in step with novel_peptides.NONCODING_DEFAULT, which is the authority.
# What each --six-frame flag means, for the log and the run report.
SIXFRAME_MODE_SAYS = {
    "all": "every annotated transcript in the reference (--six-frame)",
    "coding": ("the CDS of the protein-coding transcripts only "
               "(--six-frame-coding)"),
}
# The ledger's columns, kept in step with novel_peptides.DROPPED_FIELDS so the
# two steps' drops land in one table.
DROPPED_FIELDS = ("sample_id", "peptide", "hla_allele", "gene", "origin",
                  "transcript", "chrom", "junction", "strand", "frame",
                  "frame_support", "biotype", "orf_id", "drop_reason",
                  "drop_matched")


def strip_version(k):
    """ENST00000587961.1 -> ENST00000587961; anything else unchanged."""
    return k.rsplit(".", 1)[0] if re.match(r"^\w+\.\d+$", k or "") else k


def selection_index(selection):
    """{version-stripped id: the id as the selection table spells it}.

    A candidate carries the GTF's versioned transcript and a published
    supplementary matrix is almost always keyed unversioned, so without this
    the membership test misses every row and the run ranks nothing.
    """
    out = {}
    for k in selection:
        out.setdefault(strip_version(k), k)
    return out


def selected_genes_from_gtf(gtf, selection, nover):
    """{gene symbol: the selected id of one of its transcripts}.

    Taking this from the candidate rows alone is not enough: if the isoform
    the selection picked produced no candidate of its own -- no ORF long
    enough, say -- its gene would never be registered, and the siblings that
    WERE tiled would still be discarded. That is the HLWHSATSL case: the ORF
    was attributed to ENST00000416982 while the selection held
    ENST00000669109, two isoforms of one lncRNA.
    """
    out = {}
    tid_re = re.compile(r'transcript_id "([^"]+)"')
    gn_re = re.compile(r'gene_name "([^"]+)"')
    opener_ = (gzip.open(gtf, "rt") if str(gtf).endswith(".gz")
               else open(gtf))
    with opener_ as fh:
        for line in fh:
            if not line or line[0] == "#":
                continue
            f8 = line.rsplit("\t", 1)[-1]
            m = tid_re.search(f8)
            if not m:
                continue
            t = m.group(1)
            k = (t if t in selection
                 else nover.get(strip_version(t), ""))
            if not k:
                continue
            g = gn_re.search(f8)
            if g and g.group(1) not in out:
                out[g.group(1)] = k
    return out


def match_selection(r, selection, nover, fusion_alias):
    """Which selected id covers this candidate row, or "" for none."""
    keys = [r.get("transcript", ""), r.get("gene", "")]
    if r.get("origin", "") == "fusion":
        # A fusion candidate carries GENE1--GENE2 in both transcript and
        # gene, which cannot tell two junctions of one pair apart. orf_id
        # carries the junction, and that is the grain a transcript-level
        # matrix is keyed at, so try it first and then the un-tagged alias of
        # the quantifier's own id.
        keys.insert(0, r.get("orf_id", ""))
        keys.append(fusion_alias.get(r.get("orf_id", ""), ""))
    keys = [k for k in keys if k]
    for k in keys:
        if k in selection:
            return k
    for k in keys:
        hit = nover.get(strip_version(k))
        if hit:
            return hit
    return ""
NONCODING_BIOTYPES_DEFAULT = ("lincRNA,lncRNA,processed_transcript,antisense,"
                              "antisense_RNA,sense_intronic,sense_overlapping,"
                              "bidirectional_promoter_lncRNA,macro_lncRNA,"
                              "processed_pseudogene,unprocessed_pseudogene,"
                              "transcribed_unprocessed_pseudogene,"
                              "transcribed_processed_pseudogene,"
                              "retained_intron,TEC,misc_RNA")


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
                                      "symbol", "gene_id", "transcript_id",
                                      "transcript", "target_id", "name", "id")
                     if k in low), None)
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
    ap.add_argument("--sample-id", "--patient", dest="patient", default="",
                    help="label written to the sample_id column of every "
                         "row. One run per sample.")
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
    ap.add_argument("--max-candidates", type=int, default=0,
                    help="stop before scoring if the candidate table is "
                         "larger than this, rather than starting a run that "
                         "will not finish. 0 (default) means no limit. Worth "
                         "setting on a cluster, where the alternative is "
                         "finding out twelve hours later: repeat annotation "
                         "tiled in six frames can reach tens of millions of "
                         "peptides, and MHCflurry scores a few thousand a "
                         "second.")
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
    ap.add_argument("--six-frame", dest="six_frame", action="store_true",
                    help="six-frame reference check against EVERY annotated "
                         "transcript in the reference. A non-coding ORF "
                         "peptide is in a frame of its own source transcript "
                         "by construction, so for that class the search can "
                         "only say yes: those hits are recorded in "
                         "in_reference_sixframe and the rows are kept. The "
                         "junction and unannotated classes are dropped on a "
                         "hit, which is the question they are asking.")
    ap.add_argument("--six-frame-coding", dest="six_frame_coding",
                    action="store_true",
                    help="the narrower check: six frames of the CDS of the "
                         "protein-coding transcripts only, nothing else. The "
                         "source transcript of a non-coding ORF is not in the "
                         "set, so a hit is evidence and every class is dropped "
                         "on one. This is the default when a non-coding class "
                         "is on. With --build-sixframe the CDS FASTA is built "
                         "for you; with your own --sixframe-fasta, give a CDS "
                         "FASTA (make_transcriptome.py --feature CDS).")
    ap.add_argument("--known-junctions",
                    help="junctions seen in normal tissue, to subtract. "
                         "Without this the novel-junction class is novel "
                         "versus the annotation, not tumour-specific.")
    cls = ap.add_argument_group(
        "which candidate classes to produce",
        "Give none of these and you get the default: novel junctions and "
        "unannotated ORFs, plus the variant class if you passed --vcf and the "
        "fusion class if you passed --fusions. Give any of them and you get "
        "exactly those. Every class is checked against the reference "
        "proteome and, with --sixframe-fasta or --build-sixframe, against a "
        "six-frame translation of the reference transcripts, so what "
        "survives is sequence the reference does not contain anywhere.")
    cls.add_argument("--novel-junctions", "--noveljunctions",
                     "--novel-junction", dest="noveljunctions",
                     action="store_true",
                     help="peptides spanning a splice junction that is in "
                          "your GTF and not in the reference annotation.")
    cls.add_argument("--unannotated", "--intergenic", dest="unannotated",
                     action="store_true",
                     help="ORFs in assembled transcripts that overlap no "
                          "reference EXON: intergenic loci, loci inside "
                          "introns, and retained introns. Anything "
                          "transcribed from somewhere the annotation does "
                          "not call exonic. See --unannotated-vs to measure "
                          "against gene spans instead, which is the older "
                          "and narrower rule.")
    cls.add_argument("--noncoding", action="store_true",
                     help="ORFs in annotated non-coding transcripts "
                          "(lincRNA, antisense, retained intron, processed "
                          "transcript, pseudogenes). They are in the "
                          "annotation, so no other class reaches them, and "
                          "they have no annotated protein. Restricted to the "
                          "genes in your --tpm table unless you override it, "
                          "because tiling every lincRNA in GENCODE is tens "
                          "of millions of peptides.")
    cls.add_argument("--lincrna", "--lincRNA", dest="lincrna",
                     action="store_true",
                     help="ORFs in transcripts the reference GTF labels "
                          "lincRNA or lncRNA. The transcripts are annotated, "
                          "so no other class reaches them, and they carry no "
                          "annotated protein. Restricted to the genes in "
                          "your --tpm table unless --noncoding-genes says "
                          "otherwise. --noncoding is the same class widened "
                          "to antisense, retained intron, processed "
                          "transcript and the pseudogenes.")
    cls.add_argument("--novel-variant", "--novelvariant", "--novelmut",
                     dest="novelmut", action="store_true",
                     help="peptides spanning a somatic variant from --vcf: "
                          "substitutions, in-frame indels, and the whole "
                          "novel tail a frameshift creates. Implied by "
                          "--vcf when no other class flag is given.")
    cls.add_argument("--fusion", action="store_true",
                     help="peptides spanning a gene fusion. The class needs "
                          "the calls, so passing --fusions FILE turns it on "
                          "by itself and this flag is only needed alongside "
                          "other class flags.")
    cls.add_argument("--ref-only", "--refonly", dest="ref_only",
                     action="store_true",
                     help="the opposite of all of the above: tile the "
                          "reference proteome for the expressed genes and "
                          "produce no novel class at all. Use it for a "
                          "baseline of ordinary self peptides to compare the "
                          "novel ones against.")
    ap.add_argument("--noncoding-genes",
                    help="gene symbols to restrict the non-coding class to "
                         "(default: the genes in --tpm)")
    ap.add_argument("--noncoding-biotypes",
                    help="comma-separated transcript biotypes for the "
                         "non-coding class. Default: lincRNA, antisense, "
                         "retained_intron, processed_transcript and the "
                         "pseudogene classes.")
    ap.add_argument("--no-novel", action="store_true",
                    help=argparse.SUPPRESS)
    ap.add_argument("--no-annotated", action="store_true",
                    help=argparse.SUPPRESS)
    ap.add_argument("--no-intergenic", action="store_true",
                    help=argparse.SUPPRESS)

    var = ap.add_argument_group("somatic variants and fusions (optional)")
    var.add_argument("--vcf",
                     help="per-sample VCF of somatic variants. Turns on the "
                          "variant class: the reference CDS is rebuilt from "
                          "--genome, the ALT allele substituted, and every "
                          "peptide touching the change emitted. The REF "
                          "allele is checked against the genome, so a VCF "
                          "from another build is refused rather than "
                          "mistranslated.")
    var.add_argument("--sample",
                     help="which sample column of a multi-sample VCF to "
                          "read. Variants genotyped 0/0 or ./. there are "
                          "skipped.")
    var.add_argument("--keep-filtered", action="store_true",
                     help="translate variants whose FILTER is not PASS as "
                          "well (default: PASS and '.' only)")
    var.add_argument("--fusions",
                     help="a fusion caller's output: Arriba's fusions.tsv or "
                          "STAR-Fusion's coding-effect table. A GTF cannot "
                          "hold an interchromosomal fusion, which is why "
                          "this is a separate input; a same-strand "
                          "readthrough between neighbours is caught by the "
                          "junction class already.")
    var.add_argument("--fusion-format", default="auto",
                     choices=["auto", "arriba", "starfusion"],
                     help="default auto, decided from the header")
    var.add_argument("--drop-sixframe", action="store_true",
                     help="for the variant and fusion classes, drop peptides "
                          "that also occur in a six-frame translation of the "
                          "reference instead of recording them in the "
                          "in_reference_sixframe column. Off by default: a "
                          "frameshift tail is an alternative frame of the "
                          "reference by construction, so dropping those "
                          "removes exactly the peptides the class exists to "
                          "find. No normal cell translates that frame, "
                          "because no normal cell carries the frameshift.")
    var.add_argument("--min-fusion-confidence", default="",
                     choices=["", "low", "medium", "high"],
                     help="Arriba only: drop calls below this confidence")
    ap.add_argument("--in-frame-only", action="store_true",
                    help="keep only junction peptides whose frame agrees "
                         "with the reference CDS (frame_support = "
                         "reference_cds), dropping frameshift junctions.")
    ap.add_argument("--unannotated-vs", "--intergenic-vs", default="exon",
                    dest="unannotated_vs", choices=["gene", "exon"],
                    help="what an assembled transcript must not overlap to "
                         "belong to the unannotated class. exon (default): "
                         "no reference exon, so intergenic loci, loci inside "
                         "introns and retained introns all qualify. gene: "
                         "the older, narrower rule, no reference gene span "
                         "at all, which excludes everything intronic and "
                         "treats an intronic transcript as an unannotated "
                         "piece of its host gene.")
    ap.add_argument("--unannotated-pad", "--intergenic-pad", type=int,
                    dest="unannotated_pad", default=0,
                    help="how far an assembled transcript must be from the "
                         "reference feature it is measured against (default "
                         "0: touching one is enough to exclude it). With "
                         "--unannotated-vs gene, raise it to around 1000 to "
                         "keep unannotated UTR extensions out of the class. "
                         "Against exons, a large pad would exclude most "
                         "intronic loci, which defeats the purpose.")
    ap.add_argument("--require-atg", action="store_true",
                    help="keep only de novo ORFs that begin at a methionine. "
                         "Off by default, because a stop-to-stop ORF can be "
                         "translated from a non-AUG start and excluding those "
                         "would miss real ligands. On a repeat or TE "
                         "annotation it is the single largest reduction in "
                         "candidate count, and the most defensible one: an "
                         "ORF with no start codon is the weakest hypothesis "
                         "in the table.")
    ap.add_argument("--no-restrict-to-expression", action="store_true",
                    help="tile every transcript in --gtf, not only those your "
                         "abundance table names. By default the junction and "
                         "unannotated classes are restricted to the "
                         "identifiers in --tpm, or to the transcripts the "
                         "group selection chose when --matrix is used, "
                         "because on a repeat or TE annotation tiling the "
                         "whole GTF is millions of ORFs and exhausts memory "
                         "before the scoring step.")
    ap.add_argument("--min-orf-aa", type=int, default=20,
                    help="shortest de novo ORF, in amino acids, that the "
                         "unannotated and non-coding classes will tile "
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
    sel.add_argument("--id-column", metavar="COLUMN",
                     help="which column of --matrix identifies a row. By "
                          "default the first of transcript_id, transcript, "
                          "target_id, gene_symbol, gene, gene_name, symbol, "
                          "gene_id, name, id, feature that the matrix has, "
                          "so a transcript-level table is keyed on the "
                          "transcript and a gene-level one on the gene. If "
                          "that column has repeated values the run stops and "
                          "names the alternatives, because collapsing rows "
                          "onto a repeated id discards data; pass the "
                          "repeating column here to accept the collapse "
                          "deliberately.")
    sel.add_argument("--highlight-on", action="append", default=[],
                     metavar="SAMPLE",
                     help="mark selected transcripts that are ON in this "
                          "sample. Repeat for several; all must be on. The "
                          "mark reaches every candidate row as a 'highlight' "
                          "column, so you can pull that subset out of the "
                          "ranked tables. It marks, it does not filter: "
                          "selection is unchanged.")
    sel.add_argument("--highlight-any", default="", metavar="S1,S2",
                     help="and at least one of these must be on as well, for "
                          "'present in my line of interest and in at least "
                          "one other'.")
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

    # ---- which classes this run produces ---------------------------------
    # The tool's job is novel peptides, so the novel classes are the default
    # and the annotated proteome is the thing you have to ask for. Naming any
    # class flag means exactly those classes and nothing else.
    chosen = any([a.noveljunctions, a.unannotated, a.noncoding, a.lincrna,
                  a.novelmut, a.fusion, a.ref_only])
    if a.ref_only and (a.noveljunctions or a.unannotated or a.noncoding
                       or a.lincrna or a.novelmut or a.fusion):
        sys.exit("--ref-only produces no novel class, so it cannot be "
                 "combined with one. Drop it, or drop the others.")
    if a.ref_only:
        do_junction = do_intergenic = do_noncoding = False
        do_variant = do_fusion = False
        do_annotated = True
    elif chosen:
        do_junction = a.noveljunctions
        do_intergenic = a.unannotated
        do_noncoding = a.noncoding or a.lincrna
        do_variant = a.novelmut
        do_fusion = a.fusion
        do_annotated = False
    else:
        do_junction = do_intergenic = True
        do_noncoding = False
        do_variant = bool(a.vcf)
        do_fusion = bool(a.fusions)
        do_annotated = False
    # The old negative flags still work, so existing scripts do not break.
    if a.no_novel:
        do_junction = do_intergenic = do_noncoding = False
    if a.no_intergenic:
        do_intergenic = False
    if a.no_annotated:
        do_annotated = False
    if a.lincrna and not a.noncoding_biotypes:
        a.noncoding_biotypes = "lincRNA,lncRNA"
    if do_variant and not a.vcf:
        sys.exit("--novel-variant needs --vcf: the variant class is built from "
                 "the sample's own variants, not from the annotation.")
    if do_fusion and not a.fusions:
        sys.exit("--fusion needs --fusions: a fusion cannot be read off a "
                 "GTF, so a caller's output has to be supplied.")
    if a.vcf and not do_variant:
        log("NOTE: --vcf was given but the class flags you chose do not "
            "include --novel-variant, so the VCF is not used.")
    if a.fusions and not do_fusion:
        log("NOTE: --fusions was given but the class flags you chose do not "
            "include --fusion, so the fusion calls are not used.")
    do_novel = do_junction or do_intergenic or do_noncoding
    # Two ways to run the six-frame check and no more. Coding is the default
    # whenever a non-coding class is on, because there the whole-transcriptome
    # set contains the class's own source transcripts and can only say yes.
    if a.six_frame and a.six_frame_coding:
        sys.exit("give --six-frame or --six-frame-coding, not both")
    if (a.sixframe_fasta or a.build_sixframe) and not (a.six_frame
                                                       or a.six_frame_coding):
        would = "--six-frame-coding" if do_noncoding else "--six-frame"
        sys.exit(
            f"this run does a six-frame reference check, so it needs "
            f"--six-frame or --six-frame-coding. The two search sets answer "
            f"different questions and which one a run used has to be on the "
            f"command, not inferred from the other flags: a reader of the "
            f"command should not have to know that a non-coding class "
            f"changes it.\n"
            f"  --six-frame          every annotated transcript in the "
            f"reference\n"
            f"  --six-frame-coding   the CDS of the protein-coding "
            f"transcripts only\n"
            f"For the classes this command asks for, {would} is the one that "
            f"used to be chosen for you.")
    sixframe_mode = "coding" if a.six_frame_coding else "all"
    a.no_intergenic = not do_intergenic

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
                *(["--id-column", a.id_column] if a.id_column else []),
                "--stats", os.path.join(a.out_dir, "selection_stats.tsv"),
                "--report", os.path.join(a.out_dir, "selection_report.txt")]
        for g in a.group:
            scmd += ["--group", g]
        if a.test:
            scmd += ["--test", a.test]
        if a.reference:
            scmd += ["--reference", a.reference]
        for h in a.highlight_on:
            scmd += ["--highlight-on", h]
        if a.highlight_any:
            scmd += ["--highlight-any", a.highlight_any]
        subprocess.run(scmd, check=True)
        a.tpm = selected
        with open(selected) as fh:
            rdr = csv.DictReader(fh, delimiter="\t")
            # The selection step names this column after whichever column it
            # keyed the matrix on -- transcript_id for a transcript-level
            # matrix, gene_symbol for a gene-level one -- so read it by
            # position rather than by a fixed name.
            idcol = (rdr.fieldnames or ["gene_symbol"])[0]
            for r in rdr:
                selection[r[idcol]] = (r.get("selection", ""),
                                       r.get("log2fc", ""),
                                       r.get("highlight", ""))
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

    # ---- 0b. the six-frame reference, built if asked ---------------------
    # Every class is checked against this, so it is built before any of them.
    if a.build_sixframe:
        if not (a.reference_gtf and a.genome):
            sys.exit("--build-sixframe needs --reference-gtf and --genome")
        if a.sixframe_fasta:
            sys.exit("give either --build-sixframe or --sixframe-fasta, "
                     "not both")
        # The search set the mode asks for: whole transcripts for
        # --six-frame, coding sequence alone for --six-frame-coding. Two
        # different files, so two different names -- building one and using
        # it for the other check would silently answer a different question.
        feature = "CDS" if sixframe_mode == "coding" else "exon"
        built = os.path.join(
            a.out_dir, "reference_cds.fa.gz" if feature == "CDS"
            else "reference_transcripts.fa.gz")
        if os.path.exists(built):
            log(f"\nreusing {built}")
        else:
            log(f"\n=== step 0: building the {feature} FASTA ===")
            subprocess.run(
                [sys.executable, os.path.join(HERE, "make_transcriptome.py"),
                 "--reference-gtf", a.reference_gtf, "--feature", feature,
                 "--genome", a.genome, "--out", built], check=True)
        a.sixframe_fasta = built

    # ---- 1. novel: junctions and unannotated ORFs -------------------------
    if do_novel:
        for need in ("reference_gtf", "genome"):
            if not getattr(a, need):
                sys.exit(f"--{need.replace('_', '-')} is required for the "
                         f"junction, unannotated and non-coding classes")
        # With --noncoding and no assembly of your own, the reference stands
        # in for both sides of the diff: it has no novel junctions against
        # itself, which is correct, and the non-coding class is read off the
        # annotation anyway. That is the lincRNA-counts-only case.
        if not a.gtf:
            if not do_noncoding:
                sys.exit("--gtf is required for the junction and unannotated "
                         "classes: they are a diff of your assembly against "
                         "the reference. Pass --noncoding or --lincrna to "
                         "work from the reference annotation alone, or "
                         "--ref-only for annotated peptides only.")
            log("no --gtf: working from the reference annotation alone, so "
                "the novel-junction and unannotated classes are empty and only "
                "the non-coding class is produced")
            a.gtf = a.reference_gtf
            a.no_intergenic = True
            do_intergenic = False
            do_junction = False
        nov = os.path.join(a.out_dir, "candidates_novel.tsv")
        orf_fa = os.path.join(a.out_dir, "novel_orfs.faa")
        cmd = [sys.executable, os.path.join(HERE, "novel_peptides.py"),
               "--gtf", a.gtf, "--reference-gtf", a.reference_gtf,
               "--genome", a.genome, "--proteome", a.proteome,
               "--lengths", a.lengths, "--alleles", a.alleles,
               "--expression", a.tpm, "--patient", a.patient,
               "--min-orf-aa", str(a.min_orf_aa),
               "--unannotated-pad", str(a.unannotated_pad),
               "--unannotated-vs", a.unannotated_vs,
               "--flank-width", str(a.flank_width),
               "--out", nov,
               "--orf-fasta", orf_fa,
               "--report", os.path.join(a.out_dir, "novel_report.txt")]
        if a.no_restrict_to_expression:
            cmd.append("--no-restrict-to-expression")
        if a.require_atg:
            cmd.append("--require-atg")
        cmd += (["--reference-check", "sixframe",
                 "--sixframe-fasta", a.sixframe_fasta]
                if a.sixframe_fasta else ["--reference-check", "proteome"])
        if a.known_junctions:
            cmd += ["--known-junctions", a.known_junctions,
                    "--junction-coords", a.junction_coords]
        if not do_intergenic:
            cmd.append("--no-unannotated")
        if not do_junction:
            cmd.append("--no-junction")
        # Build the search set out of the coding transcripts, so that a
        # six-frame hit on a non-coding ORF peptide means what the check is
        # there to establish: the peptide is already made from a transcript
        # that is translated. The older form of this left the non-coding
        # biotypes out instead, which still asked the question against every
        # pseudogene and retained intron in the annotation.
        if a.sixframe_fasta:
            cmd += ["--six-frame-coding" if sixframe_mode == "coding"
                    else "--six-frame"]
            log(f"  six-frame search set: "
                f"{SIXFRAME_MODE_SAYS[sixframe_mode]}")
        cmd += ["--dropped-out", os.path.join(a.out_dir,
                                              "dropped_novel.tsv")]
        if do_noncoding:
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
        elif not (do_variant or do_fusion or do_annotated):
            sys.exit("the GTF classes produced nothing and no other class "
                     "was asked for, so there is nothing to score. See the "
                     "messages above.")
        else:
            log("  the GTF classes produced nothing; continuing with the "
                "other classes. If you expected junction or unannotated "
                "candidates, read the messages above before using this run.")
        if not a.sixframe_fasta:
            log("  NOTE: no --sixframe-fasta, so the reference check was "
                "against the proteome only. A novel peptide can still exist "
                "in an unannotated frame of a reference transcript.")

    # ---- 1b. somatic variants from the VCF -------------------------------
    if do_variant:
        if not (a.reference_gtf and a.genome):
            sys.exit("the variant class needs --reference-gtf and --genome: "
                     "the CDS is rebuilt from the genome so the ALT allele "
                     "can be substituted and translated")
        log("\n=== step 1b: somatic variants ===")
        vout = os.path.join(a.out_dir, "candidates_variant.tsv")
        vcmd = [sys.executable, os.path.join(HERE, "variant_peptides.py"),
                "--vcf", a.vcf, "--reference-gtf", a.reference_gtf,
                "--genome", a.genome, "--proteome", a.proteome,
                "--lengths", a.lengths, "--alleles", a.alleles,
                "--patient", a.patient, "--expression", a.tpm,
                "--flank-width", str(a.flank_width), "--out", vout,
                "--orf-fasta", os.path.join(a.out_dir, "variant_proteins.faa"),
                "--report", os.path.join(a.out_dir, "variant_report.txt")]
        vcmd += (["--reference-check", "sixframe",
                  "--sixframe-fasta", a.sixframe_fasta]
                 if a.sixframe_fasta else ["--reference-check", "proteome"])
        if a.sample:
            vcmd += ["--sample", a.sample]
        if a.keep_filtered:
            vcmd.append("--keep-filtered")
        # An empty VCF, or one with only non-coding variants, is a result and
        # not a crash: the other classes still have something to say.
        if a.drop_sixframe:
            vcmd.append("--drop-sixframe")
        if subprocess.run(vcmd).returncode == 0 and os.path.exists(vout):
            parts.append(vout)
        else:
            log("  the variant class produced nothing; see the messages "
                "above before concluding the sample has no coding variants.")

    # ---- 1c. fusions from a caller ---------------------------------------
    if do_fusion:
        log("\n=== step 1c: gene fusions ===")
        fout = os.path.join(a.out_dir, "candidates_fusion.tsv")
        fcmd = [sys.executable, os.path.join(HERE, "fusion_peptides.py"),
                "--fusions", a.fusions, "--fusion-format", a.fusion_format,
                "--proteome", a.proteome, "--lengths", a.lengths,
                "--alleles", a.alleles, "--patient", a.patient,
                "--expression", a.tpm,
                "--flank-width", str(a.flank_width), "--out", fout,
                "--orf-fasta", os.path.join(a.out_dir, "fusion_proteins.faa"),
                "--report", os.path.join(a.out_dir, "fusion_report.txt")]
        fcmd += (["--reference-check", "sixframe",
                  "--sixframe-fasta", a.sixframe_fasta]
                 if a.sixframe_fasta else ["--reference-check", "proteome"])
        if a.min_fusion_confidence:
            fcmd += ["--min-confidence", a.min_fusion_confidence]
        if a.drop_sixframe:
            fcmd.append("--drop-sixframe")
        if subprocess.run(fcmd).returncode == 0 and os.path.exists(fout):
            parts.append(fout)
        else:
            log("  the fusion class produced nothing; see the messages above.")

    # ---- 2. annotated candidates from the expressed proteome -------------
    if do_annotated:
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
            w = csv.writer(fh, delimiter="\t", lineterminator="\n")
            w.writerow(["sample_id", "peptide", "hla_allele", "gene", "tpm",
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
        sys.exit("nothing to do: no candidate class was produced. Give at "
                 "least one of --novel-junctions, --unannotated, --lincrna, "
                 "--noncoding, --novel-variant, --fusions or --ref-only, or none of "
                 "them for the default.")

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
    fields = ["sample_id", "peptide", "hla_allele", "gene", "tpm",
              "tpm_source", "origin",
              "transcript", "chrom", "junction", "strand", "frame",
              "frame_support", "biotype", "n_flank", "c_flank",
              "junction_offset_in_peptide", "orf_id",
              "in_reference_sixframe"]
    if selection:
        fields += ["selection", "log2fc", "highlight", "selection_key"]
    # A quantifier tags its fusion rows (FUS|GENE1--GENE2|bp1|bp2) while the
    # fusion class names the same junction GENE1--GENE2|bp1|bp2, so the
    # un-tagged form of every selected id is registered as an alias. Built
    # once, outside the row loop.
    fusion_alias = {}
    if selection:
        from fusion_peptides import untagged_fusion_keys  # noqa: E402
        fusion_alias = untagged_fusion_keys(selection)
    # Two id questions the exact membership test used to get wrong, and both
    # of them emptied real runs:
    #
    #   - a candidate carries the GTF's versioned transcript
    #     (ENST00000587961.1) while a published supplementary matrix is keyed
    #     unversioned (ENST00000587961), so nothing ever matched;
    #   - the non-coding class admits a transcript whose GENE is in the
    #     abundance table and then tiles every isoform of it, but a
    #     transcript-level selection names only the isoform it picked, so the
    #     candidates built from the other isoforms were discarded after being
    #     built.
    #
    # Version suffixes are stripped on both sides, and a candidate whose own
    # transcript was not selected inherits from a selected isoform of its own
    # gene. selection_key records which id actually matched, so an inherited
    # row is visible in the table rather than passing as a direct hit.
    selection_nover = selection_index(selection)

    def direct_key(r):
        return match_selection(r, selection, selection_nover, fusion_alias)

    # The gene a selected id belongs to, resolved through the reference GTF.
    # Taking it from the candidate rows alone is not enough: if the isoform
    # the selection picked produced no candidate of its own -- no ORF long
    # enough, say -- its gene would never be registered, and the siblings
    # that WERE tiled would still be discarded. That is the HLWHSATSL case:
    # the ORF was built from ENST00000416982 while the selection held
    # ENST00000669109, two isoforms of one lncRNA.
    gene_selected, n_inherited = {}, 0
    if selection and a.reference_gtf:
        gene_selected = selected_genes_from_gtf(a.reference_gtf, selection,
                                                selection_nover)
        if gene_selected:
            log(f"  {len(gene_selected):,} of the selected ids resolve to a "
                f"gene in {os.path.basename(a.reference_gtf)}, so a tiled "
                f"isoform of one of those genes is kept even when the "
                f"selection named a different isoform")
    if selection:
        for p in parts:
            with open(p) as fh:
                for r in csv.DictReader(fh, delimiter="\t"):
                    g = (r.get("gene") or "").strip()
                    if g and g not in gene_selected:
                        k = direct_key(r)
                        if k:
                            gene_selected[g] = k
    total, perclass, dropped = 0, {}, {}
    # Every candidate this step discards goes here, beside the ones the
    # reference check discarded in step 1. A drop that leaves no record is
    # indistinguishable from a candidate that was never built, which is how
    # eight of a paper's validated ligands came to be reported as "not
    # predicted" by a run that had in fact built and then binned them.
    ledger = os.path.join(a.out_dir, "dropped_candidates.tsv")
    ledger_fh = open(ledger, "w", newline="")
    ledger_w = csv.DictWriter(ledger_fh, delimiter="\t",
                              fieldnames=list(DROPPED_FIELDS),
                              extrasaction="ignore", lineterminator="\n")
    ledger_w.writeheader()
    n_ledger = 0
    nov_dropped = os.path.join(a.out_dir, "dropped_novel.tsv")
    if os.path.exists(nov_dropped):
        with open(nov_dropped) as dfh:
            for d in csv.DictReader(dfh, delimiter="\t"):
                ledger_w.writerow(d)
                n_ledger += 1
    with open(allc, "w", newline="") as fh:
        w = csv.DictWriter(fh, delimiter="\t", fieldnames=fields,
                           extrasaction="ignore", lineterminator="\n")
        w.writeheader()
        for p in parts:
            for r in csv.DictReader(open(p), delimiter="\t"):
                row = {k: r.get(k, "") for k in fields}
                if selection:
                    # The novel classes come from the GTF diff, not from the
                    # abundance table, so without this a junction in an
                    # unselected gene would survive with no TPM and sink to
                    # the bottom unranked instead of being excluded.
                    # Transcript first, then gene: a TE or de novo table is
                    # keyed by transcript id, and the selection table carries
                    # whatever key the matrix had.
                    g = direct_key(r)
                    if not g:
                        g = gene_selected.get((r.get("gene") or "").strip(),
                                              "")
                        if g:
                            n_inherited += 1
                    if g not in selection:
                        dropped[r.get("origin", "")] = dropped.get(
                            r.get("origin", ""), 0) + 1
                        d = dict(r)
                        d["drop_reason"] = (
                            f"no selected transcript or gene under the "
                            f"{a.selection} rule")
                        d["drop_matched"] = ""
                        ledger_w.writerow(d)
                        n_ledger += 1
                        continue
                    (row["selection"], row["log2fc"],
                     row["highlight"]) = selection[g]
                    row["selection_key"] = g
                w.writerow(row)
                total += 1
                perclass[r.get("origin", "")] = perclass.get(
                    r.get("origin", ""), 0) + 1
    ledger_fh.close()
    if os.path.exists(nov_dropped):
        os.remove(nov_dropped)
    log(f"  {n_ledger:,} discarded candidates recorded in {ledger}, each "
        f"with the reason and, for a reference-check drop, the reference "
        f"sequence that matched")
    if n_inherited:
        log(f"  {n_inherited:,} candidates were kept on a selected isoform of "
            f"their own gene rather than on their own transcript; "
            f"selection_key in the table says which")
    if a.max_candidates and total > a.max_candidates:
        sys.exit(
            f"{total:,} candidates, over the --max-candidates limit of "
            f"{a.max_candidates:,}, so nothing was scored or annotated. The table is in "
            f"{allc} and the counts per class are above.\n"
            f"To cut it down: raise --min-tpm so fewer loci are selected, "
            f"raise --min-orf-aa so short ORFs are not tiled, tighten the "
            f"group selection, or restrict --lengths to one length. Then "
            f"re-run. Raise --max-candidates if you do mean to score this "
            f"many.")

    if want_proc:
        log("\n=== step 2.5: antigen generation terms ===")
        # One FASTA for every class that has its own protein: de novo ORFs,
        # mutant proteins, fusion proteins. The signal-peptide and ERAP1
        # steps key on orf_id, so a class whose protein is missing here
        # silently stays "mature" instead of being called.
        fa_known = os.path.join(a.out_dir, "novel_orfs.faa")
        pieces = [q for q in (fa_known,
                              os.path.join(a.out_dir, "variant_proteins.faa"),
                              os.path.join(a.out_dir, "fusion_proteins.faa"))
                  if os.path.exists(q) and os.path.getsize(q)]
        if len(pieces) > 1:
            fa_known = os.path.join(a.out_dir, "all_novel_proteins.faa")
            with open(fa_known, "w") as out:
                for q in pieces:
                    with open(q) as fh:
                        out.write(fh.read())
        elif pieces:
            fa_known = pieces[0]
        if (a.signalp and not a.orf_proteins
                and os.path.exists(fa_known) and os.path.getsize(fa_known)):
            # Their prediction, our sequences: without the sequences the call
            # cannot be placed and the row silently stays mature.
            a.orf_proteins = fa_known
        if not a.signalp and not a.no_signal_prediction:
            fa = fa_known
            if os.path.exists(fa) and os.path.getsize(fa):
                sp_out = os.path.join(a.out_dir, "novel_proteins_sp.txt")
                spdir = os.path.join(HERE, "processing", "signalp_free")
                subprocess.run(
                    [sys.executable, os.path.join(spdir, "sp_predict.py"),
                     "--fasta", fa, "--out", sp_out,
                     "--threshold", str(a.signal_threshold)], check=True)
                a.signalp = sp_out
                a.orf_proteins = fa
                log("  signal peptides on the de novo ORFs predicted with "
                    "the bundled model. See processing/signalp_free/README.md "
                    "for what it gets wrong; pass --signalp to use SignalP "
                    "6.0 output instead, or --no-signal-prediction to skip.")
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
                  "tpm", "sixframe_fasta", "known_junctions", "vcf",
                  "fusions"):
            fh.write(f"  {k}: {getattr(a, k) or '(none)'}\n")
        if selection:
            fh.write(f"  groups: {', '.join(a.group)}\n")
            fh.write(f"  selected in: {a.test or '(second group)'} against "
                     f"{a.reference or '(first group)'}\n")
            fh.write(f"  selection mode: {a.selection}\n")
            if a.highlight_on or a.highlight_any:
                fh.write(f"  highlighted: on in "
                         f"{', '.join(a.highlight_on) or '(none)'}"
                         + (f" and in at least one of {a.highlight_any}"
                            if a.highlight_any else "") + "\n")
        fh.write(f"  alleles: {a.alleles}\n  lengths: {a.lengths}\n")
        sf_says = (SIXFRAME_MODE_SAYS[sixframe_mode] if a.sixframe_fasta
                   else "(no six-frame check)")
        fh.write(f"  six-frame search set: {sf_says}\n")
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
        fh.write("  - unannotated and non-coding ORFs are hypotheses; "
                 "nothing here shows they are translated\n")
        if do_variant:
            fh.write("  - variant peptides are as good as the VCF: an "
                     "unfiltered germline variant here becomes a 'novel' "
                     "peptide that every cell in the body presents\n")
        if do_fusion:
            fh.write("  - the fused protein is the caller's translation, "
                     "not ours. A wrong breakpoint or isoform there is a "
                     "wrong peptide here\n")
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
