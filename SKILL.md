---
name: novel-ligand-candidates
description: From an assembled GTF, and optionally a per-sample VCF or fusion calls, generate and rank novel HLA class-I peptide candidates: novel splice junctions, unannotated ORFs, lincRNA ORFs, somatic variants and gene fusions. Use for neojunction, neoantigen and non-canonical ligand discovery when the input is RNA-seq rather than a peptide list.
---

# Novel ligand candidates from an assembled transcriptome

Turn an assembled GTF, a TPM table and optionally a per-sample VCF into ranked
novel peptide candidates: sequence the reference proteome does not contain
anywhere. Scoring is done by the bundled `rare-ligand-presence` tool.

Five classes, each a different way of being absent from the reference:

| class | source | how it is asked for |
| --- | --- | --- |
| `novel_junction` | a splice junction in the user's GTF that the annotation lacks | default, or `--novel-junctions` |
| `unannotated` | an ORF in a transcript overlapping no reference exon: intergenic loci, loci inside introns, retained introns | default, or `--unannotated` |
| `noncoding_orf` | an ORF in an annotated non-coding transcript | `--noncoding`, or `--lincrna` for lincRNA only |
| `novel_variant` | a peptide spanning a somatic variant: substitution, in-frame indel, or a frameshift's whole novel tail | `--vcf`, or `--novel-variant` |
| `fusion` | a peptide spanning a gene fusion, from Arriba or STAR-Fusion | `--fusions`, or `--fusion` |

Pass no class flag and the default is junctions and unannotated ORFs, plus the
variant class if `--vcf` was given and the fusion class if `--fusions` was.
Pass any class flag and only those classes run. `--ref-only` is the opposite:
ordinary peptides tiled from the reference proteome, no novel class at all,
as a baseline.

**A fusion cannot be read off a GTF.** A GTF line carries one chromosome, so
an interchromosomal fusion cannot be written in one. A same-strand readthrough
between neighbouring genes can be, and the junction class already catches it.
For anything else the user needs a caller's output. If they ask for fusions
and have no caller output, say that and point at Arriba or STAR-Fusion rather
than pretending the GTF covers it.

The question this answers is which candidates are worth taking into the lab
from transcriptomic data alone: which to order for tetramer or multimer
staining, which to chase by targeted mass spectrometry, and which to leave out
of a panel. Predictions rest on four kinds of evidence, each reported in its
own column: HLA binding (MHCflurry 2.0 with real flanks), antigen generation
(NetCleave cleavage, ERAP1 trimming, the signal-peptide call, the ProteaSMM
pair alongside), transcript abundance, and predicted mass-spec detectability.
Say which of these carried a candidate when reporting it; `term_source` and the
per-term columns make that visible. It does **not** predict immunogenicity.

Use this when the input is RNA-seq. If the user already has a list of
peptides, use the `rare-ligand-presence` skill directly instead; this one is
about getting from a transcriptome to that list.

## Where the code is

This skill is instructions only. The scripts and the fitted model live in the
`rare-ligand-rank` package, which must be unzipped somewhere the shell can
reach. Call that directory `$PACK`. **Ask the user for the path on first use
and do not guess it.** If they do not have it, stop and say so rather than
reimplementing any of this: the model weights cannot be reconstructed.

Everything here needs a shell. In a session with no shell, say that plainly
and do not attempt a partial answer.

## Setup, once per machine

```bash
bash $PACK/setup.sh          # venv, MHCflurry, model download, both self-tests
```

Needs outbound network for a one-time ~200 MB model download. On a cluster,
run it on a login node. It ends by running both self-tests; **both must pass
before any real run**:

```bash
python $PACK/tool/scripts/selftest.py   # 28 checks, the scoring model
python $PACK/selftest_novel.py          # 54 checks, the junction machinery
python $PACK/selftest_variants.py       # 76 checks, variants, fusions, TE inputs
```

`$PACK/examples/` holds a miniature, self-consistent dataset: a 7 kb genome,
an annotation, an assembly, a TPM table, a VCF with one variant of each
interesting kind, and an Arriba-style fusion call. Run the pipeline on it
first, before the user's data, so a failure is attributable. See
`$PACK/examples/README.md` for what each file should produce.


## The run

```bash
python $PACK/run_pipeline.py \
    --gtf           assembled.gtf \
    --reference-gtf gencode.annotation.gtf.gz \
    --genome        GRCh38.primary_assembly.genome.fa.gz \
    --proteome      uniprot_human.fasta.gz \
    --tpm           tpm.tsv \
    --vcf           sample.vcf \
    --alleles       "HLA-A*02:01,HLA-B*07:02" \
    --sample-id      SAMPLE_ID \
    --build-sixframe --six-frame \
    --known-junctions normals_junctions.tsv \
    --out-dir       run_SAMPLE_ID
```

Run it once per sample: alleles, variants and abundances are per-sample, and
pooling them scores every peptide against every allele in the file. A VCF with
several sample columns needs `--sample NAME`; the run refuses to guess.

## The variant class

`--vcf` turns it on. The reference CDS is rebuilt from the genome, the ALT
allele substituted, and every peptide touching the change emitted. Things to
say when using it:

- **The REF allele is checked against the genome.** A VCF from a different
  build is refused for that variant and counted, not mistranslated. If most
  variants are refused, the VCF and `--genome` disagree; chromosome naming
  (`chr1` versus `1`) is the usual cause and the run says so.
- **A frameshift's novel tail is the whole point.** Everything from the
  variant to the new stop is novel protein, so the class emits every window
  of it, not one peptide. Expect many more rows from a frameshift than from a
  substitution.
- **Synonymous variants disappear by themselves.** Their peptides are in the
  reference proteome, so the novelty check drops them. No special case, and
  nothing to configure.
- **Only PASS variants are used** unless `--keep-filtered` is given.
- **A germline variant left in the VCF becomes a "novel" peptide that every
  cell in the body presents.** The tool cannot tell. Ask whether the VCF is
  somatic-filtered before reporting variant candidates, and put it in the
  write-up.
- Only variants inside an annotated CDS are translated. Ones in UTRs,
  introns and non-coding transcripts are skipped and counted; the report says
  how many.

## The fusion class

`--fusions` takes Arriba's `fusions.tsv` or STAR-Fusion's coding-effect
table, detected from the header. The fused protein is the caller's own
translation: a wrong breakpoint or isoform there is a wrong peptide here, and
that belongs in the write-up. Arriba fills `peptide_sequence` only for fusions
it can translate, and STAR-Fusion needs the coding-effect table rather than
the abridged one; the run says how many calls it had to skip and why.
`--min-fusion-confidence` filters Arriba's confidence column.

**The annotated proteome is not produced unless you ask.** The default is
novel classes only. `--ref-only` tiles the reference proteome for the
expressed genes and produces no novel class, for a baseline to compare
against.

**Non-coding genes need `--noncoding`.** An annotated lincRNA, antisense
transcript, retained intron or pseudogene is in the reference, so it is
neither a novel junction nor unannotated, and it has no protein in the
proteome, so the annotated class never tiles it. Without `--noncoding` the
pipeline silently returns nothing for it. The class is restricted to the genes
in `--tpm` unless overridden.

**If the user has only non-coding counts, `--gtf` is not needed.** Give
`--reference-gtf`, `--genome`, `--proteome`, `--tpm`, `--alleles` and
`--noncoding`: the reference stands in for both sides of the diff, the two
novel classes come out empty, and only the non-coding and annotated classes
are produced.

**Counts are not TPM, and a TE table is always counts.** The header may say
otherwise. Run `counts_to_tpm.py --counts X --gtf Y` first, which divides by
each feature's length and renormalises per sample. TE and repeat features
differ in length by orders of magnitude, so without it a short LTR with real
expression ranks as though it were silent. Library sizes are not needed:
TPM normalises within a sample, so they cancel. Read the report's count of
ids that got no length before going on; if it is most of them, the count
table and the GTF disagree about id style and the join is wrong.

**A repeat or TE annotation needs `--unannotated-vs exon`.** The default,
`gene`, asks whether a transcript overlaps any reference gene span, so an
intronic TE copy is excluded as a probable unannotated piece of its host.
For TE work "novel" usually means outside everything annotated as exonic,
intronic copies included, which is `--unannotated-vs exon`, normally with
`--unannotated-pad 0`. Say which was used: the two give very different
candidate counts from the same input.

**Set `--max-candidates` on a cluster run over repeat annotation.** Millions
of TE loci tiled in six frames is tens of millions of peptides and MHCflurry
scores a few thousand a second. The flag stops the run before scoring and
says how to cut it down, instead of the user finding out twelve hours later.

**Abundance has no ceiling here.** The scoring tool alone saturates the
abundance term at 100 TPM, so every gene above that ranks alike. This
pipeline defaults to `--expression-cap none`, keeping the whole range, scaled
by the highest TPM in the user's expression table rather than by the candidate
list, so the same gene scores the same in every run against that table. Use
`--expression-cap 100` only to reproduce an earlier capped run, and say which
was used. If the user will compare two runs built on different expression
tables, pass `--expression-denominator` with a fixed number, or the column
means something different in each.

**Insist on TPM, not raw counts.** Counts are not length-normalised and the
abundance term reads the number as abundance, so a short gene is ranked as
though it were lowly expressed. lincRNAs are short, so this matters most
there. The pipeline warns when a column looks like counts; it cannot fix it.
Say so rather than running on counts and reporting the ranking as if it were
sound.

Two helpers build the reference inputs:

```bash
# the six-frame FASTA, if you would rather have it as a file than use --build-sixframe
python $PACK/make_transcriptome.py --reference-gtf ... --genome ... --out tx.fa.gz

# the CDS-only version, which is what --six-frame-coding searches
python $PACK/make_transcriptome.py --reference-gtf ... --genome ... \
    --feature CDS --out cds.fa.gz

# the normals junction panel, from GTEx or from the user's own normals
python $PACK/known_junctions.py --gtex GTEx_..._junctions.gct.gz \
    --min-reads 5 --min-samples 10 --out gtex_junctions.tsv
python $PACK/known_junctions.py --star normals/*/SJ.out.tab \
    --min-reads 5 --min-samples 2 --out normal_junctions.tsv
```

## The two rankings

Every run writes both. Neither is a probability.

| file | score | question it answers |
| --- | --- | --- |
| `top50_blindspot*.tsv` | `term x (1 - p_detect) x expression_weight` | likely presented, **and likely missed by mass spectrometry** |
| `top50_presence*.tsv` | `term x expression_weight` | likely presented, **detectability ignored** |

Plus one of each per class present in the run: `_novel_junction`,
`_unannotated`, `_noncoding_orf`, `_novel_variant`, `_fusion`, and
`_annotated` under `--ref-only`. Report which ranking a candidate came from. They differ only by
the `(1 - p_detect)` factor, so a peptide high in one and low in the other is
positioned by predicted detectability rather than by biology, and
`run_report.txt` counts those.

`term` is `--binding-term`: `presentation` (default, affinity plus C-terminal
cleavage), `p_bind` (affinity alone), or `composite` (affinity and cleavage,
weighted by hand). TAP transport is deliberately not modelled: it is the third
independent step in presentation, no usable copy of the published matrix was
available, and a fabricated one would be worse than none. Say that if asked,
rather than implying presentation is fully modelled. Prefer the default for
novel classes: a junction peptide or
a de novo ORF peptide has had no selection for being processable, and
affinity alone over-predicts it.

## Selecting transcripts by group

If the user names a mutant, treatment or condition and its control, use
`--matrix` with two `--group NAME=sample,sample` instead of `--tpm`, and set
`--selection`. Giving both `--tpm` and `--matrix` is refused.

```bash
python $PACK/run_pipeline.py \
    --matrix tpm_matrix.tsv \
    --group WT=sampleA,sampleC --group Mut=sampleD,sampleE \
    --test Mut --reference WT --selection unique \
    --reference-gtf ... --genome ... --proteome ... \
    --alleles "HLA-A*02:01" --out-dir run_mut
```

The group names are the user's; the sample names must match the matrix header
exactly. Columns in no group are ignored.

`--highlight-on SAMPLE` and `--highlight-any S1,S2` mark a subset of the
selected transcripts, for "present in my line of interest and in at least one
other". The mark arrives as a `highlight` column on every candidate row, so
the subset can be pulled out of the ranked tables afterwards. It marks and
does not filter: say so, because a highlighted row is not better evidence
than an unhighlighted one, only a different question.

`differential` means higher in the test group; `unique` means on in the test
group and off in the reference. Ask which they want only if their
wording fits neither; otherwise `differential` is the usual question.

The selected transcripts keep their real test-group mean TPM, so abundance
still orders the output. Never describe selection as replacing the abundance
weighting.

Say plainly that with two or three samples a group there is no usable
statistics and selection is on effect size. The Welch column in
`selection_stats.tsv` selects nothing; never quote it as significance, and
never call anything differentially expressed in the DESeq2 sense on the
strength of it.

## Antigen generation terms

The generation step runs by default, because the bundled ProteaSMM matrices
need no download. `--no-processing-terms` skips it. `--netcleave-repo` is
required for the cleavage score and is not bundled, because the NetCleave paper
states the code is open source but names no licence: ask the user for their own
checkout rather than fetching or redistributing one.

`proteasmm_const` and `proteasmm_immuno` are the two ProteaSMM matrices
(Tenzer et al., Cell Mol Life Sci 2005;62:1025). They are unbounded regression
outputs, reported and not folded into `score_term`. Do not call them NetChop,
do not compare them to `proc_netcleave`, and do not ask the user to license
NetChop 3.1: both matrices beat NetChop's 20S network across that paper's test
sets.

Never tell the user the difference between them isolates proteasome form. Both
training sets share the same constitutive-proteasome casein digest, and the
paper's own Table 1 has -i beating -c even on constitutive digests, so -i is
partly just the better predictor. The difference is a tendency, and a high
`proteasmm_immuno` is not evidence that a peptide needs the immunoproteasome.

The same paper finds proteasomes unlikely to generate ligands ending in lysine.
Never penalise a charged C-terminus on processing grounds.

Signal peptides on de novo ORFs come from the bundled model, unless the user
passes `--signalp` with SignalP 6.0 output. Say which one produced a call. Never quote its accuracy on short proteins as
accuracy on lincRNA microproteins: it was measured on curated UniProt entries
enriched for secreted proteins.

The gate does reach these classes. A call is resolved by `orf_id` rather than
`gene`, and placed using `novel_orfs.faa`, which the pipeline passes for you.
It fires only when both are present; with `--signalp` alone the run says so and
leaves those rows mature.

Do not oversell it. At the default threshold the model finds about half of real
signal peptides, and a positive call on an ORF with an N-terminal hydrophobic
stretch may be a membrane anchor rather than a signal peptide.

A peptide from **inside** a signal peptide reaches MHC without the proteasome,
so cleavage is not evidence about it; those rows get
`cterm_constraint_applies = 0`. This is narrow on purpose, 2.9% of 9mer
positions in signal-peptide-bearing proteins. Never describe it as "secreted
proteins are exempt": the mature chain is processed the ordinary way, and a
straddling or unplaceable peptide counts as mature.

## Guardrails

State these when reporting results. Each one has bitten this pipeline.

1. **"Novel" means novel versus the annotation, not tumour-specific.** Without
   `--known-junctions`, a junction missing from GENCODE can be ordinary
   splicing nobody annotated. Every run that omits the panel says so in
   `MANIFEST.txt`; carry that caveat into the write-up.
2. **Check the junction coverage figure.** A run with a normals panel prints
   what fraction of reference junctions the panel covers. A real panel covers
   most of them. If it is low, `--junction-coords` is wrong (`intron1` for
   STAR/regtools/GTEx, `bed`, or `exon`) and nothing was subtracted. Do not
   report the novel list until that figure is high.
3. **Never pass the genome as `--sixframe-fasta`.** Six frames of the genome
   contain every novel peptide there could be, so the check drops everything.
   Use the transcriptome, or `--build-sixframe`.
   **A six-frame hit means different things to different classes.** For the
   junction and unannotated classes it means the novelty was an artefact, so
   the peptide is dropped. For the non-coding, variant and fusion classes the
   peptide is in a frame of a reference transcript by construction: a lincRNA
   ORF has no annotated frame, and a frameshift tail is literally the shifted
   frame of the reference CDS, so an unqualified search can only ever say
   yes.

   **Two search sets, and no more, and one of them has to be named.**
   `--six-frame` searches every annotated transcript in the reference.
   `--six-frame-coding` searches the CDS of the protein-coding transcripts and
   nothing else, and is what a non-coding run wants; `--build-sixframe` then
   builds `reference_cds.fa.gz` through `make_transcriptome.py --feature CDS`
   rather than the transcript FASTA. One of the two is required on any run
   that does a six-frame check at all, so that the command says which set it
   used; a run with neither `--sixframe-fasta` nor `--build-sixframe` does no
   six-frame check and takes neither flag.

   The flag decides what a hit does to a non-coding ORF candidate, because
   that is what the hit means. Under `--six-frame` such a peptide is in a
   frame of its own source transcript by construction, so the search can only
   say yes: the hit is recorded in `in_reference_sixframe` and the row is
   kept. Under `--six-frame-coding` the source transcript is not in the set,
   so the hit is evidence and the row is dropped like any other. The junction
   and unannotated classes are dropped on a hit either way, which is the
   question they are asking. Say which flag the run used; `MANIFEST.txt` and
   `novel_report.txt` both record it.

   **A six-frame hit is always an untranslated frame.** The reference
   proteome check runs first, over the same peptides, and the translated
   frame of a CDS is the protein. So a peptide still standing at the
   six-frame step can only have matched one of the other five frames. Under
   `--six-frame-coding` that is still a drop, by design: the sequence is in
   the reference. But do not report it as evidence that anything translates
   the peptide, and do not report a dropped candidate as one the tool could
   not predict. Read the ledger first.

   **Tiling and filtering have to agree about the key.** The non-coding
   class admits a transcript because its GENE is in the abundance table and
   then tiles every isoform of that gene, while a transcript-level table
   names only the isoforms it quantified. So a candidate can be built from
   one isoform and then discarded because the selection held another, and a
   candidate can be built and left with no abundance, which the scorer reads
   as a weight of 1, the maximum. Both are closed: a selected id is resolved
   to its gene through the reference GTF and a tiled isoform of that gene is
   kept, with `selection_key` naming the id that matched; and an isoform with
   no row of its own takes the highest value its gene has in the table, with
   `tpm_source` saying `sibling_isoform`. Report `tpm_source` when a rank
   turns on abundance: a fallback is the gene's number, not a measurement of
   that isoform.

   **Every drop is written down.** `dropped_candidates.tsv` in the run
   directory holds one row per discarded candidate with the reason and, for a
   reference-check drop, the reference transcript and frame the peptide was
   found in. Check it before reporting that a peptide was never predicted: a
   candidate that was tiled and then filtered is not the same claim as one
   the tool could not build, and the ledger is what tells them apart.

   The variant and fusion classes come from coding transcripts, which cannot
   be left out without gutting the check, so there the hit is recorded in
   `in_reference_sixframe` and the row kept. Report that column rather than
   implying every surviving row was absent from all six frames.
   `--drop-sixframe` restores the blunt rule for them.
4. **An unannotated or non-coding ORF is a hypothesis.** Nothing here shows it
   is translated. That takes Ribo-seq. Say "predicted ORF", never "novel
   protein", and never call a lincRNA peptide a protein product.
5. **The model does not predict immunogenicity.** Never let a report imply it.
   It predicts presentation and detection: whether a peptide is likely to be
   there, and whether a given assay is likely to see it. The output is a
   decision about which candidates to take into the lab, for tetramer or
   multimer staining or for targeted mass spectrometry, not a prediction that
   a T cell will respond.
6. **`p_detect` is not calibrated.** It orders peptides; the number is not a
   probability of anything on new data.
7. **The evidence is 9mer evidence.** 8-, 10- and 11mers are scored but far
   less well supported. Say so if the user asks for them.
8. **Peptides with abundance unknown are unranked, not zero-ranked.** They sit
   at the end of each file. Do not silently drop or promote them.
9. **A term that does not apply is not a free pass.** Where the cleavage term
   is dropped for a signal-peptide row, `--missing-term median` substitutes
   the uninformative middle so the row keeps the same variance as the rest.
   `drop` lets it carry its raw affinity rank through and over-represents
   those rows at the top. Check `term_source` before reporting such a row.
10. **An empty flank is not a neutral placeholder.** It inflates the processing
   score. The tool routes partial-flank peptides to the no-flank model; do not
   fabricate flanks to avoid that.

## Reading the output

- `MANIFEST.txt` — inputs, candidate counts per class, and the caveats that
  apply to that specific run. Read it before the tables.
- `novel_report.txt` — junctions found, reading frames, what the reference
  check dropped.
- `variant_report.txt` — variants read, how many fell in a CDS, how many were
  refused for a REF mismatch, and the split between substitution, in-frame
  indel and frameshift.
- `fusion_report.txt` — calls read, calls skipped and why.
- `run_report.txt` — columns used, dropped rows with reasons, and how much the
  two rankings and the two model arms disagree.
- `frame_support` column — `reference_cds` (agrees with the annotated frame),
  `alt_frame` (a frameshift junction, often what you want), `unknown`, or
  `de_novo_orf` for unannotated ORFs.

## Runtime

The novel classes are small: a few thousand peptides for a typical assembly,
plus the variant class, which scales with the number of coding variants and
with how many of them are frameshifts. `--ref-only` is the expensive mode,
`--top-genes` (default 100) times a few hundred 9mers each; raise it
deliberately. The non-coding class is the other way to make a run enormous,
which is why it is restricted to the genes in `--tpm`. On a cluster, submit
rather than running on a login node.
