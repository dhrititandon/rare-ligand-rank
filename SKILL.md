---
name: novel-ligand-candidates
description: From an assembled GTF plus transcript abundance, generate and rank HLA class-I peptide candidates from novel splice junctions, novel intergenic ORFs and annotated genes. Use for neojunction and non-canonical ligand discovery when the input is RNA-seq rather than a peptide list.
---

# Novel ligand candidates from an assembled transcriptome

Turn an assembled GTF and a TPM table into ranked peptide candidates in four
classes: novel splice junctions, novel intergenic ORFs, annotated non-coding
ORFs, and annotated protein-coding genes. Scoring is done by the bundled
`rare-ligand-presence` tool.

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
```

## The run

```bash
python $PACK/run_pipeline.py \
    --gtf           assembled.gtf \
    --reference-gtf gencode.annotation.gtf.gz \
    --genome        GRCh38.primary_assembly.genome.fa.gz \
    --proteome      uniprot_human.fasta.gz \
    --tpm           tpm.tsv \
    --alleles       "HLA-A*02:01,HLA-B*07:02" \
    --patient        SAMPLE_ID \
    --build-sixframe \
    --known-junctions normals_junctions.tsv \
    --out-dir       run_SAMPLE_ID
```

Run it once per sample: alleles and abundances are per-patient, and pooling
them scores every peptide against every allele in the file.

**Non-coding genes need `--noncoding`.** An annotated lincRNA, antisense
transcript, retained intron or pseudogene is in the reference, so it is
neither a novel junction nor intergenic, and it has no protein in the
proteome, so the annotated class never tiles it. Without `--noncoding` the
pipeline silently returns nothing for it. The class is restricted to the genes
in `--tpm` unless overridden.

**If the user has only non-coding counts, `--gtf` is not needed.** Give
`--reference-gtf`, `--genome`, `--proteome`, `--tpm`, `--alleles` and
`--noncoding`: the reference stands in for both sides of the diff, the two
novel classes come out empty, and only the non-coding and annotated classes
are produced.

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

Plus one of each per class: `_novel_junction`, `_novel_intergenic`,
`_annotated`, `_noncoding_orf`. Report which ranking a candidate came from. They differ only by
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

Signal peptides on de novo ORFs come from a bundled licence-free model, not
SignalP 6.0, because SignalP needs an academic licence the user cannot pass on.
Say which one produced a call. Never quote its accuracy on short proteins as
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
4. **An intergenic or non-coding ORF is a hypothesis.** Nothing here shows it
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
- `run_report.txt` — columns used, dropped rows with reasons, and how much the
  two rankings and the two model arms disagree.
- `frame_support` column — `reference_cds` (agrees with the annotated frame),
  `alt_frame` (a frameshift junction, often what you want), `unknown`, or
  `de_novo_orf` for intergenic.

## Runtime

Dominated by tiling the annotated proteome, which is `--top-genes` (default
100) times a few hundred 9mers each. The novel classes are small by
comparison. Raise `--top-genes` deliberately, and on a cluster submit it
rather than running it on a login node.
