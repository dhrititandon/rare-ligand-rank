# rare-ligand-rank

Turn an assembled transcriptome into a ranked shortlist of HLA class-I peptide
candidates, including the ones canonical pipelines never look at: novel splice
junctions, intergenic ORFs and non-coding ORFs.

## What it is for

The purpose is to decide which candidates are worth taking into the lab, from
transcriptomic data alone: which peptides to order for tetramer or multimer
staining, which to go looking for by targeted mass spectrometry, and which to
leave out of a panel you can only afford to run once.

Predictions are made on four kinds of evidence, each in its own column so you
can see what carried a candidate:

| evidence | what is predicted, and by what |
| --- | --- |
| **HLA binding** | affinity percentile and presentation score, MHCflurry 2.0, run with the peptide's real flanking sequence |
| **Antigen generation** | C-terminal proteasomal cleavage (NetCleave), ERAP1 N-terminal trimming, a signal-peptide call deciding whether the cleavage constraint applies at all, and the two ProteaSMM digest matrices reported alongside |
| **Abundance** | log-scaled TPM of the source transcript, optionally restricted to transcripts differential or unique to one sample group |
| **Mass-spec detectability** | whether MS would recover the peptide: a logistic regression and a sequence CNN, averaged in logit space and Platt-calibrated |

That last one is the unusual part, and it is what makes the output a lab plan
rather than a prediction list. A peptide can be genuinely presented and still
never appear in an elution experiment. Ranking on detectability tells you which
candidates MS should find, so a negative result means something; ranking against
it tells you which real candidates MS will keep missing, so you reach for a
tetramer instead. Both tables come out of every run.

**This does not predict immunogenicity.** Nothing here says whether a T cell
will respond to a candidate, and no column should be read that way. It
predicts presentation and detection: whether the peptide is likely to be there,
and whether a given assay is likely to see it. Immunogenicity is a separate and
much weaker question that this tool does not answer.

The tool's own performance figures are stripped from this copy on purpose,
`[withheld]` wherever a number would be, including the banner the CLI prints at
the end of every run. Do not look them up. Measure what you measure.

- Documentation site: `docs/index.html`, served by GitHub Pages from `docs/`.
- Licences and what to cite: **[THIRD_PARTY.md](THIRD_PARTY.md)** — read it
  before making this repository public.

## Contents

- [What it is for](#what-it-is-for)
- [What it does](#what-it-does)
- [Install, once](#install-once)
- [Quickstart: command line](#quickstart-command-line)
- [Quickstart: as a Claude skill](#quickstart-as-a-claude-skill)
- [Candidate classes](#candidate-classes)
- [Selecting transcripts by group](#selecting-transcripts-by-group-before-any-peptide-is-made)
- [Abundance](#abundance-no-ceiling-by-default)
- [Reference files you must fetch](#the-two-reference-files-you-have-to-build-or-fetch)
- [Input format](#input-format)
- [Output](#output-in---out-dir)
- [The two rankings](#the-two-rankings)
- [Antigen generation terms](#antigen-generation-terms)

## What it does

Immunopeptidomics has a blind spot. A peptide can be genuinely presented and
still never appear in an elution experiment, because detection depends on
ionisation, abundance and instrument behaviour rather than on biology alone.
Ranking candidates by binding affinity says nothing about that gap.

Two further gaps compound it. Standard pipelines tile the annotated proteome,
so a peptide spanning a tumour-specific splice junction, or translated from a
lincRNA, is missing from the candidate list before any scoring happens. And
they rank on plain abundance, when the question that usually matters is whether
a transcript is abundant *here and not in the control*.

This pipeline closes all three. It generates the non-canonical candidates, it
can select transcripts by sample group first, and it writes two rankings side
by side: one penalising predicted mass-spec detectability, one ignoring it.

In one run it will:

1. diff your GTF against a reference annotation and call novel junctions,
   recovering the reading frame from the reference CDS where one exists;
2. tile ORFs from transcripts that overlap no reference gene, and from
   annotated non-coding transcripts;
3. tile the reference proteome for the genes your expression table says are
   expressed;
4. drop anything already present in the reference proteome or in the six-frame
   translation of the reference transcriptome;
5. score every candidate for binding, antigen generation, abundance and
   predicted MS detectability;
6. write full rankings plus top-N tables, overall and one per candidate class.

**Two ways in.** With an assembled GTF and abundances, run `run_pipeline.py`.
With a list of candidate peptides you already have, run `rank_candidates.py`
directly; that is the original harness and skips candidate generation.

## Install, once

```bash
bash setup.sh
```

Creates `.venv/` beside this file, installs mhcflurry, numpy and pandas,
downloads the MHCflurry models into `.mhcflurry/` inside this directory, and
runs the self-test. 28 checks, all must pass. Needs outbound network for the
one-time ~200 MB model download — run it on a login node if compute nodes have
none.

## Quickstart: command line

Everything runs through `run_pipeline.py`. Use the virtualenv `setup.sh`
created, either by activating it or by calling its interpreter directly:

```bash
source .venv/bin/activate        # or prefix each command with .venv/bin/python
```

From a GTF and TPMs:

```bash
python run_pipeline.py \
    --gtf           stringtie.gtf \
    --reference-gtf gencode.v4x.annotation.gtf.gz \
    --genome        GRCh38.primary_assembly.genome.fa.gz \
    --proteome      UP000005640_9606.fasta.gz \
    --tpm           tpm.tsv \
    --alleles       "HLA-A*02:01,HLA-B*07:02" \
    --sixframe-fasta gencode.v4x.transcripts.fa.gz \
    --out-dir       run1
```

From a candidate table you already have:

```bash
python rank_candidates.py --input your_candidates.tsv --out-dir results
# or on a cluster:
sbatch run_slurm.sh /path/to/your_candidates.tsv results
```

With a mutant and a control instead of one abundance column, see
[Selecting transcripts by group](#selecting-transcripts-by-group-before-any-peptide-is-made).

Check both suites before you trust a real run. Neither needs network:

```bash
python selftest_novel.py          # 54 checks, candidate generation and selection
python tool/scripts/selftest.py   # 28 checks, the scoring model
```

`selftest_novel.py` builds a synthetic genome and annotation with known answers
and checks junction calling, frame recovery, the reference checks, the three
junction coordinate conventions, the abundance scaling, the signal-peptide gate
and the group selection rules. It takes about two seconds.

### The flags you will actually reach for

| flag | what it is for |
| --- | --- |
| `--alleles` | comma-separated, MHCflurry nomenclature. Required. |
| `--patient` | label stamped on every row. One run per sample. |
| `--noncoding` | tile ORFs from annotated lincRNAs and other non-coding transcripts. Without it they return nothing. |
| `--build-sixframe` | build the six-frame reference from the GTF and genome instead of supplying a FASTA. Cached between runs. |
| `--known-junctions` | subtract a normals panel, so "novel" means tumour-specific rather than merely unannotated. |
| `--junction-coords` | `intron1` for STAR, regtools and GTEx; also `bed` and `exon`. Getting this wrong silently subtracts nothing. |
| `--top` | rows per top-N table. Default 50. |
| `--binding-term` | `presentation` (default), `p_bind` or `composite`. |
| `--out-dir` | where everything lands. |

`python run_pipeline.py --help` lists the rest, grouped.

### On a cluster

`setup.sh` needs outbound network once, so run it on a login node. The run
itself needs none. `run_slurm.sh` is a worked submission script for the
candidate-table path; copy it and edit the resource lines for the pipeline
path.

## Quickstart: as a Claude skill

`SKILL.md` at the repository root is a Claude skill. It is instructions only:
the scripts and the fitted models stay in this repository, and the skill asks
for the path on first use.

1. Save `SKILL.md` to your Claude skills.
2. Clone this repository somewhere a shell can reach, and run `bash setup.sh`
   once.
3. Ask Claude to run the pipeline, and give it the path to the clone.

Claude will ask for the inputs it needs, choose the flags, read `MANIFEST.txt`
and the reports, and tell you which ranking a candidate came from. It works
anywhere Claude has a shell, such as Claude Code; in a chat with no shell it
will say so rather than half-answer.

The skill carries the caveats with it, so the same guardrails apply whichever
way you run it: no immunogenicity claims, predicted ORFs are hypotheses,
`p_detect` is not calibrated, and the evidence is 9mer evidence.

## Candidate classes

| class | what it is | how it is found |
| --- | --- | --- |
| `annotated` | ordinary protein-coding genes | the proteome is tiled for genes above `--min-tpm`, most abundant first |
| `novel_junction` | a splice junction in your GTF that no reference transcript has | GTF diff; only peptides straddling the new junction are kept |
| `novel_intergenic` | a transcript overlapping no reference gene | ORFs called de novo, all k-mers |
| `noncoding_orf` | an **annotated** non-coding transcript: lincRNA, antisense, retained intron, pseudogene | `--noncoding`, selected by GTF biotype; ORFs called de novo |

That last class exists because annotated non-coding genes fall through every
other one. They are in the reference annotation, so they are neither a novel
junction nor intergenic. They have no protein in the proteome, so the
annotated class never tiles them. A peptide from a lincRNA ORF is
non-canonical without the locus being novel at all, and without `--noncoding`
nothing in this pipeline reaches it.

### Working from lincRNA counts alone

If all you have is an expression table for non-coding genes, you do not need
an assembled GTF:

```bash
python run_pipeline.py \
    --reference-gtf gencode.annotation.gtf.gz \
    --genome        GRCh38.primary_assembly.genome.fa.gz \
    --proteome      uniprot_human.fasta.gz \
    --tpm           linc_tpm.tsv \
    --alleles       "HLA-A*02:01,HLA-B*07:02" \
    --noncoding \
    --out-dir       run1
```

With no `--gtf` the reference stands in for both sides of the diff, so the two
novel classes are empty and only `noncoding_orf` and `annotated` are produced.
The non-coding class is restricted to the genes in your `--tpm` table, because
tiling every lincRNA in GENCODE is tens of millions of peptides and the ones
you have no abundance for cannot be ranked anyway.

**Give it TPM, not raw counts.** Counts are not comparable between genes of
different length, and the abundance term reads the number as abundance, so a
short gene is ranked as though it were lowly expressed. lincRNAs are short,
so this bites hardest exactly here. The pipeline warns if your column looks
like counts, but it cannot fix it: divide by effective length and scale to a
million first.

## Selecting transcripts by group, before any peptide is made

Plain TPM asks whether a transcript is abundant. Most antigen pipelines ask a
different question: whether it is abundant **here and not in the control**.
Give a sample matrix and two groups and the pipeline asks the second one.

```bash
python run_pipeline.py \
    --matrix tpm_matrix.tsv \
    --group WT=sampleA,sampleC \
    --group Mut=sampleD,sampleE \
    --test Mut --reference WT \
    --selection unique \
    --gtf assembled.gtf --reference-gtf gencode.v45.gtf \
    --genome GRCh38.primary_assembly.genome.fa \
    --proteome UP000005640_9606.fasta.gz \
    --alleles "HLA-A*02:01" --out-dir results
```

`--matrix` is your own table, one row per gene or transcript and one column
per sample, with the headers exactly as you name them in `--group`. Columns
not in any group are ignored, so a matrix carrying extra samples needs no
editing. Use `--matrix` **instead of** `--tpm`; giving both is refused.

`--selection` is the parameter that picks the question:

| mode | kept when |
| --- | --- |
| `differential` | higher in `--test` by at least `--min-log2fc` (default 1.0, a doubling) and reaching `--min-tpm` there |
| `unique` | **on** in the test group and **off** in the reference: at least `--min-tpm` in at least `--min-group-samples` test samples, and at or below `--max-off-tpm` (default 0.5) in *every* reference sample |
| `either` | the union, with the `selection` column saying which rule each row met |

A gene at 40 TPM in mutant against 0.2 in wild type is unique. One at 40
against 12 is differential but not unique. `--pseudocount` (default 1.0 TPM) is
added to both means before the ratio so a zero denominator cannot produce an
infinite fold change; raise it to be more conservative about low-abundance
transcripts.

**Abundance still ranks within the selection.** What is passed to the rest of
the pipeline is the test group's mean TPM for the selected transcripts, not the
fold change, so a selected transcript at 200 TPM still outweighs a selected one
at 5. Selection decides what gets tiled; abundance still orders what comes out.

Selection runs before candidate generation on purpose. Running it afterwards
would score peptides from transcripts that were never of interest and then
discard the work, and the abundance denominator would be taken over all of them
rather than over the set you care about. A novel junction whose gene was not
selected is dropped too, with a count in the log, since the junction classes
come from the GTF diff rather than from the abundance table and would otherwise
survive with no TPM at all.

Three files land in `--out-dir`: `selected_abundance.tsv`, which becomes the
abundance table, `selection_stats.tsv` with every transcript's group means,
fold change and how close it came, and `selection_report.txt`.

**What this is not.** With two or three samples a group there is no usable
statistics, and this does not pretend otherwise: selection is on effect size
and on presence/absence. A Welch t-test appears in the stats file once a group
has three or more samples, as a sanity column only. It selects nothing, it is
not corrected for multiple testing, and at that n it is badly underpowered. For
calibrated differential expression run DESeq2 or limma-voom on the counts and
feed the result in as the matrix, or hand the pipeline your own shortlist as
`--tpm`. A TPM ratio is also not a ratio of molecules if library composition
shifted between the groups, which it does when a treatment moves a large
fraction of the transcriptome, and nothing here can see that.

## Abundance: no ceiling by default

`expression_weight` is `log(1 + TPM) / log(1 + denominator)`. The scoring tool
on its own uses a ceiling of 100 TPM, which means every gene at or above it
scores 1 and a 100 TPM gene ranks identically to a 5,000 TPM one. **This
pipeline defaults to `--expression-cap none` instead**, which keeps the whole
range and normalises by the highest TPM in your expression table, so above
100 TPM abundance starts counting again.

Pass `--expression-cap 100` to reinstate the ceiling, which is what you want
if you are comparing against earlier capped runs. The run report and the
manifest record which was used.

**The denominator comes from your expression table, not from the candidate
list.** It is the highest TPM in `--tpm`, which is a property of that table, so
the same gene scores the same in every run against it and two panels can be
compared. Taking it from the scored peptides instead would make
`expression_weight` a property of which candidates happened to be in the batch:
the same gene at 50 TPM would score 0.395 in one run and 0.633 in another, and
anyone diffing two panels would see an artefact. `--expression-denominator`
fixes it to a number if you need the column to mean the same thing across
different expression tables too, or takes `p999` for the 99.9th percentile,
which is less exposed to one outlier gene. Whichever is used is printed and
recorded in the manifest, and in uncapped runs the constant itself is written
into the output as an `expression_denominator` column, since an uncapped
weight means nothing without the number it was divided by.

How much removing the ceiling changes your ranking depends on how many genes
clear 100 TPM. On the model's own validation set B, 8.1% of rows sat pinned at
exactly 1.000 and spread from 0.464 to 1.000 once uncapped. For lincRNAs,
mostly well below 100, it changes almost nothing.

## The two reference files you have to build or fetch

**The six-frame FASTA.** Pass `--build-sixframe` and the pipeline makes it
from your `--reference-gtf` and `--genome`, caches it in the output directory
and reuses it. A few minutes on GRCh38. Downloading GENCODE's own transcript
FASTA is faster, but building it guarantees the FASTA matches the GTF you are
diffing against, which matters if your reference is filtered or lifted over.
`make_transcriptome.py` does the same thing standalone.

**The normals junction panel.** `known_junctions.py` builds it from either
source:

```bash
# GTEx, ~50 tissues
python known_junctions.py --gtex GTEx_Analysis_v10_STARv2.7.10a_junctions.gct.gz \
    --min-reads 5 --min-samples 10 --out gtex_junctions.tsv

# or your own normals, one SJ.out.tab per sample
python known_junctions.py --star normals/*/SJ.out.tab \
    --min-reads 5 --min-samples 2 --out normal_junctions.tsv
```

Coordinate conventions are the trap here, because getting one wrong subtracts
nothing and says nothing. `--junction-coords` is explicit: `intron1` (default,
1-based first and last base of the intron: STAR, regtools, GTEx), `bed`
(0-based half-open) or `exon` (flanking exon bases). Every run that uses a
panel prints what fraction of reference junctions the panel covers. **A
normals panel should cover most annotated junctions.** If that figure is low
the convention is wrong, not the biology, and the run says so.

## Input format

TSV or CSV, with a header. **Two columns are required:**

| column | meaning |
| --- | --- |
| `peptide` | an 8-11mer of the 20 standard amino acids. Case is ignored. |
| `hla_allele` | one or more alleles, separated by `;` `,` `/` or spaces. `HLA-A*02:01`, `A*02:01` and `A0201` are all accepted. |

**The rest are optional and change what the tool can do:**

| column | effect if present |
| --- | --- |
| `patient` | rows are grouped by it and each group is scored against its own alleles. **Supply this if your rows come from more than one person** — without it every peptide is scored against the union of every allele in the file, which inflates binding for peptides whose real restricting allele belongs to someone else. |
| `gene` | source gene symbol; needed for the abundance term. |
| `tpm` | abundance of that gene in your tumour, any linear unit. Needs `gene` too. Without the pair, `expression_weight` is 1 for every peptide and contributes nothing to the ranking. |
| `n_flank`, `c_flank` | the residues flanking the peptide in its source protein or ORF. When **both** are present, MHCflurry scores processing with its with-flanks model, so `processing_score` and `presentation_score` reflect whether the proteasome can cut the peptide out at all, not only whether it binds. `run_pipeline.py` fills these in for you. A peptide with one flank or neither is scored with the no-flank model instead. Leave a flank you do not know empty and the tool routes that peptide correctly; the run log counts both cases. |

An empty flank is not a neutral placeholder. MHCflurry picks a different
processing model depending on whether flanks were passed at all, and an empty
string only ever inflates the score. Measured on MHCflurry 2.5.40:

| peptide | no flank | both flanks | n only | c only | both empty |
| --- | --- | --- | --- | --- | --- |
| TEIMSNVQL | 0.324 | 0.306 | 0.599 | 0.458 | 0.617 |
| SIINFEKLA | 0.118 | 0.164 | 0.554 | 0.392 | 0.583 |

A half-known flank is inflated about as badly as an empty one, and c-only is
barely better than n-only, so there is nothing to recover by treating partial
as partial. That is why both flanks are required.
| `origin` | a candidate class, e.g. `annotated`, `novel_junction`, `novel_intergenic`. Used only to split the top-N tables. |

Column names are matched case-insensitively, and common spellings work:
`sequence` / `mut_peptide` / `mt_epitope_sequence` for peptide, `hla` / `allele`
/ `mhc` for the allele, `sample` / `patient_id` for patient, `gene_symbol` /
`hugo_symbol` for gene, `fpkm` / `cpm` / `expression` for tpm. Every other
column in your file is carried through to the output unchanged, so you can keep
your own identifiers alongside the scores.

`TEMPLATE.tsv` is a three-row example.

## Output, in `--out-dir`

| file | contents |
| --- | --- |
| `ranked_blindspot.tsv` | every row, every column the tool emits prefixed `rl_`, sorted by `score_blindspot` |
| `ranked_presence.tsv` | the same rows sorted by `score_presence` |
| `top50_blindspot.tsv`, `top50_presence.tsv` | the head of each, `--top` rows |
| `top50_<mode>_<class>.tsv` | one per `origin` class: annotated, novel_junction, novel_intergenic |
| `*_noseqnet.tsv` | every one of the above with the sequence CNN switched off |
| `ranked.tsv` | a copy of `ranked_blindspot.tsv`, for anything expecting the old name |
| `run_report.txt` | columns used, groups and allele counts, every dropped row with its reason, and how much the rankings disagree |
| `MANIFEST.txt` | (pipeline only) inputs, candidate counts per class, and the caveats that apply to the run |
| `novel_report.txt` | (pipeline only) junctions found, frames, and what the reference check dropped |

Nothing is dropped silently. Peptides outside 8-11, non-standard residues, and
rows with no usable allele are listed in the report with their input line
number.

## The two rankings

Every run writes both, because they answer different questions and neither is
the right one in general.

| ranking | formula | what it is for |
| --- | --- | --- |
| `score_blindspot` | `term x (1 - p_detect) x expression_weight` | peptides likely presented that **mass spectrometry would miss**. MS detectability is penalised. Use it to pick targets peptidomics could not have found. |
| `score_presence` | `term x expression_weight` | the same candidates with **no penalty for being detectable**: most likely to be on the cell at all, whether or not a spectrometer would see it. Use it when you want the best candidates full stop. |

They differ by exactly the `(1 - p_detect)` factor, so a peptide near the top
of one and the bottom of the other is one whose position is being driven by
predicted detectability rather than by binding, processing or abundance.
`run_report.txt` counts how many peptides move more than a quarter of the list
between them, and the overlap of the two top deciles.

### What `term` is

`term` stands for "can be presented at all", and `--binding-term` chooses it:

- `presentation` (default) — MHCflurry's presentation score, which combines
  binding affinity with C-terminal cleavage. With `n_flank`/`c_flank` supplied
  it uses real flanking context. This is the NetChop/NetCTLpan idea: cleavage
  and transport fail independently of affinity, so affinity alone
  over-predicts. It matters most for the novel classes — a junction peptide or
  a de novo ORF peptide has had no selection at all for being processable, and
  can be a flawless binder the proteasome never liberates.
- `p_bind` — affinity alone. This reproduces the original `blind_spot_score`
  exactly, so use it when you want to compare against earlier runs.
- `composite` — an explicit weighted sum of rank-normalised affinity and
  cleavage (`--weights`, default `0.77,0.23`, NetCTLpan's own ratio with its
  TAP weight removed), for when you want to set that balance yourself. The
  components are rank-normalised **within your run**, so the number is a
  statement about your candidate list and not comparable across runs. That is
  why it is not the default.

## Antigen generation terms

`--processing-terms` annotates candidates **before** ranking, so the cleavage
score and the signal-peptide call feed the presentability term rather than
arriving as inert columns after the order is fixed.

```bash
python run_pipeline.py ... --processing-terms \
    --netcleave-repo /path/to/NetCleave \
    --binding-term composite --cleavage-source netcleave
```

| option | what it adds |
| --- | --- |
| `--netcleave-repo` | `proc_netcleave`, a proteasomal cleavage score. **Not bundled**: NetCleave is MIT on the BSC page but ships no LICENSE file, so you supply your own checkout. Its numpy reimplementation was checked against upstream tensorflow on 500 contexts, max abs difference 2.2e-07. |
| `--uniprot-signal` | signal-peptide and transmembrane annotation for 20,188 genes. Bundled, no licensed tool needed. |
| `--signalp` | SignalP 6.0 output, for ORFs absent from UniProt: the novel and non-coding classes. Without it the bundled licence-free model is run instead; `--no-signal-prediction` turns that off, and `--signal-threshold` moves its cutoff from the default 0.9. |
| `--erap1` | per-patient ERAP1 genotype. Without it the population average is used. |
| `--proteasmm` | `proteasmm_const`, `proteasmm_immuno` and their difference: a matched constitutive / immunoproteasome pair. **Bundled**, no download. Because it needs nothing from you, the generation step now runs by default; `--no-processing-terms` skips it and `--no-proteasmm` skips just this pair. |

### The two ProteaSMM matrices

ProteaSMM, from epytope (BSD-3): Tenzer et al., Cell Mol Life Sci
2005;62:1025. A 10-residue window around the C-terminal cut, six residues
upstream and four downstream. Cite Tenzer for the values; epytope's copy is the
published figure-1 matrices reparameterised so alanine is zero in each column,
with the shift folded into the offset, which leaves window scores unchanged.

**What the pair does not do.** An earlier version of this file said the
difference between the two matrices reads as proteasome form alone. That is
wrong, and the paper says so. Both training sets contain the same casein digest
made with the constitutive proteasome; only the added enolase digest differs,
and the authors write that pure training sets "would obviously be preferable".
Table 1 then has ProteaSMM-i outscoring -c on almost every test set including
constitutive digests, AUC 0.73 against 0.71 on pooled constitutive data, which
the authors themselves call contrary to expectation. So part of what -i scores
higher on is simply that -i is the better predictor.

Read the difference as a tendency. A high `proteasmm_immuno` is **not** evidence
that a peptide requires the immunoproteasome.

The reason to prefer this over NetChop is narrower than I first put it, and it
still holds: both matrices beat NetChop's 20S network across the paper's test
sets, AUC 0.64 to 0.82. Nothing in this pack asks you to license NetChop 3.1.

One further caveat: the scores are unbounded regression outputs, not
probabilities, so compare them to each other and not to `proc_netcleave`.

For those reasons the pair is **reported, not scored**: it does not enter
`score_term`.

A related finding from the same paper, which the processing terms already
respect: proteasomes appear unlikely to generate ligands ending in lysine, with
TPPII the suggested alternative route. So a charged C-terminus is not grounds
for penalising a candidate, and nothing here penalises one.

### Signal peptides on ORFs that are not in UniProt

SignalP 6.0 and Phobius both need an academic licence, and DeepSig pins a
Python and TensorFlow that no longer install, so a model fitted on UniProt's
own human signal-peptide annotations is bundled instead. It writes SignalP
6.0's output format, so real SignalP output can be dropped in via `--signalp`
with nothing else changing.

The pipeline writes `novel_orfs.faa`, one protein record per de novo ORF named
by its `orf_id`, and runs the model on it. The id is per ORF rather than per
gene on purpose: one transcript can carry several ORFs across strands and
frames, and a signal-peptide call belongs to the ORF a peptide actually came
from, not to the locus.

Cross-validated on 20,058 reviewed human proteins: presence AUC 0.973, and
0.937 against transmembrane-only negatives; cleavage site exact 0.753, within
±2 0.863. The default threshold of 0.9 gives precision 0.93 at recall 0.54, and
is set high deliberately, because a positive call lifts the cleavage constraint
and so pushes a row **up** the ranking, which makes a false positive costlier
than a miss. About 70% of its false positives are transmembrane proteins, whose
N-terminal hydrophobic helix resembles a signal peptide's h-region; that is the
confusion Phobius exists to fix and this model does not fix it.

Do not read any of those figures as accuracy on lincRNA microproteins. They are
measured on reviewed UniProt entries, which are curated and enriched for
secreted proteins, and uncurated microproteins are not represented in them at
all.

**What it takes to fire.** The call is resolved by `orf_id`, in preference to
`gene`: for a de novo ORF the gene column is either empty or whatever gene the
ORF overlaps, and matching that would attach an unrelated protein's signal
peptide to the ORF, which is a wrong call in the promoting direction. Placing
the call inside the ORF then needs the sequence, which comes from
`--orf-proteins`; the pipeline passes `novel_orfs.faa` for you, including when
you bring your own `--signalp` output. Give `--signalp` on its own and the run
says the call cannot be placed and leaves those rows mature, rather than
reaching nothing in silence.

Verified on the fixture: of 119 intergenic rows, 8 inside the predicted signal
peptide get `cterm_constraint_applies = 0`, 8 straddling the cleavage site stay
mature with the constraint on, and 103 mature rows keep it. Annotated and
junction rows are untouched.

The gate is still only as good as the model behind it, which finds about half
of real signal peptides at the default threshold and mistakes membrane anchors
for them.

### The signal-peptide gate, for genes that are in UniProt

A peptide cut out of a signal peptide reaches MHC without the proteasome, so a
low C-terminal cleavage score is not evidence against it. Those rows get
`cterm_constraint_applies = 0` and `--honour-cterm-constraint` stops the
cleavage term being applied to them.

This is deliberately narrow. The flag is 0 only for peptides lying **inside**
the annotated signal peptide, which is 2.9% of 9mer positions in
signal-peptide-bearing proteins. The mature chain of a secreted protein is
processed the ordinary way, largely by retrotranslocation into the cytosol and
the proteasome, so the constraint still applies to it. A peptide straddling the
cleavage site counts as mature. An unplaceable peptide counts as mature too,
because removing the constraint raises a score, so the conservative direction
is to keep it on.

**`--missing-term` matters here.** A term that does not apply is not a free
pass. With `drop`, the row renormalises over its remaining terms and carries
its raw affinity rank straight through, landing nearer both extremes than any
blended row can, which over-represents signal-peptide rows at the top. The
default `median` substitutes 0.5, the uninformative middle of a percentile, so
the row keeps the same variance as every other. Every row records which was
used in `term_source`.

### TAP is not modelled

Presentation needs three things that fail independently: cleavage, TAP
transport, and binding. Two of the three are covered. TAP is not, and no
substitute is supplied: the published matrix was not available in a form this
package could carry, and a fabricated one would give you a column that looks
like a TAP prediction and is not one. In NetCTLpan's own weighting TAP carries
0.025 against 0.225 for cleavage, so this is the smallest of the three terms
to be missing, which is a reason not to worry much and not a reason to pretend
otherwise.

Things the tool does not do, which matter when you interpret a ranking:

- **It does not predict immunogenicity.** Whether a T cell responds is a
  separate question with its own, much weaker, documented result.
- **`p_detect` is not calibrated.** It orders peptides usefully; the number
  itself is not a probability of anything on your data.
- **The evidence behind it is 9mer evidence.** 8-, 10- and 11mers are accepted
  and scored, but they are far less well supported.
- **"Novel" means novel versus the annotation, not tumour-specific.** A
  junction missing from GENCODE can be ordinary splicing nobody annotated.
  Pass `--known-junctions` with junctions from GTEx or your own normals to
  subtract them. Without that file the novel-junction table is not a list of
  tumour-specific targets, and the manifest says so.
- **An intergenic ORF is a hypothesis.** Nothing here shows it is translated;
  that takes Ribo-seq. The cleavage and abundance terms are the only
  plausibility filter applied.
- **Use the reference transcriptome for `--sixframe-fasta`, not the genome.**
  Six frames of the whole genome contain every novel peptide you are looking
  for, the real ones included, so checking against it drops everything.

If a gene has no abundance value the row gets an empty `expression_weight` and
`blind_spot_score`, is kept out of the ranking, and is listed at the end. That
is deliberate: a gene nobody measured should not outrank one that was measured.
