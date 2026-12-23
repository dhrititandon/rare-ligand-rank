# rare-ligand-presence

Rank peptides that are **likely presented on HLA class I but invisible to
standard immunopeptidomics**, from an MHC allele list plus transcript
abundance and/or an existing peptidome.

It is built for the case where someone has run MS on a tumour, believes rare
or non-canonical ligands are being presented, and cannot see them. The output
is a ranked panel to synthesise and chase with targeted MS or a sensitive
immunological assay — tetramer/multimer staining, synthetic-peptide-spiked
targeted peptidomics.

Tumour-agnostic and allele-agnostic. Nothing in it is specific to any one
cancer type or to HLA-A\*02:01.

**It does not predict immunogenicity.** That is measured, not assumed, and the
number is in the limits table below.

---

## Install

```bash
git clone https://github.com/<you>/rare-ligand-presence.git
cd rare-ligand-presence
pip install -r requirements.txt
mhcflurry-downloads fetch models_class1_presentation   # ~200 MB, once
python scripts/selftest.py                             # expect 28/28 passed
```

Python 3.9+. The fitted detectability model ships in the repository
(`data/detectability_model.json` and `data/seqnet_model.json`), so scoring needs
no network, no scikit-learn and no PyTorch — the convolutional net's forward
pass is 40 lines of numpy. scikit-learn and PyTorch are only needed to *retrain*
them (`requirements-train.txt`).

For transcript-driven runs, fetch a proteome once (~15 MB, not committed):

```bash
python scripts/fetch_proteome.py proteome/human.fasta.gz
```

## The three input modes

**An MHC allele list is always required.** Everything else depends on the data
you have.

### 1. Transcripts only

```bash
python -m rareligand.cli \
  --alleles     "HLA-A*02:01,HLA-A*03:01,HLA-B*07:02,HLA-B*44:02" \
  --transcripts expression.tsv \
  --proteome    proteome/human.fasta.gz \
  --top-genes   200 \
  --out         scored.tsv
```

`expression.tsv` is a TSV with columns `gene_symbol` and `tpm`. The most
abundant `--top-genes` genes are tiled into k-mers (`--lengths`, default `9`),
then scored.

### 2. Transcripts plus your own HLA peptidomics

```bash
python -m rareligand.cli \
  --alleles     alleles.txt \
  --transcripts expression.tsv \
  --proteome    proteome/human.fasta.gz \
  --peptidome   already_seen.txt --exclude-seen \
  --out         scored.tsv
```

`already_seen.txt` is one peptide per line: what your MS already recovered.
With `--exclude-seen` those are dropped, so the output is only what you have
*not* seen. Without it they are kept and flagged in `seen_in_peptidome`, which
is the right choice if you want to sanity-check the ranking against your own
recovered ligands first.

### 3. A candidate peptide list you already have

```bash
python -m rareligand.cli \
  --alleles  "HLA-A*02:01" \
  --peptides candidates.txt \
  --out      scored.tsv
```

One 8–11mer per line. Add `--transcripts` and `--gene-map` (columns `peptide`,
`gene_symbol`) if you want the abundance term to contribute; without a
transcript table that term is 1 for every peptide and the tool says so.

### Customising alleles

`--alleles` takes either a comma-separated string or a path to a file with one
allele per line, in MHCflurry nomenclature (`HLA-A*02:01`). Any class-I allele
MHCflurry supports works. Each peptide is scored against every allele and the
best-scoring allele is reported in `best_allele`.

### Other flags

| Flag | Default | Notes |
| --- | --- | --- |
| `--lengths` | `9` | `8,9,10,11` is the full class-I range, roughly 4x the work |
| `--top-genes` | `200` | runtime is roughly linear in this |
| `--min-tpm` | `1.0` | genes below this are ignored |
| `--top` | all | write only the top N rows |
| `--model` | bundled | override the detectability model |

Throughput is about 1,400 peptide-allele pairs a second. 200 genes x 9-mers x
3 alleles is about 30 seconds.

## The score

```
blind_spot_score = p_bind x (1 - p_detect) x expression_weight
```

- **`p_bind`** — from MHCflurry's binding **affinity** percentile. Deliberately
  not its presentation or processing score (see Guardrails).
- **`p_detect`** — P(MS recovers it | it is presented), from peptide
  composition. Trained on 3,462 peptides that a positive class-I T cell assay
  proves are presented, labelled by whether any class-I elution record ever
  recovered them. Both classes are presented, so the model isolates detection
  rather than biology. Sixty-nine features: nine global descriptors of the
  whole peptide, plus the one-hot identity of the residues at P1, P2 and the
  C-terminus. Largest penalties: cysteine count, C-terminal glutamate or
  aspartate, P2 lysine, length, hydrophobicity (GRAVY); largest positives:
  C-terminal tyrosine, phenylalanine or lysine, which ionise and fragment
  well.
- **`expression_weight`** — log-scaled source-gene TPM, capped at 100. Exactly
  1 for every peptide when no transcript table is supplied, which the run
  warns about: the term then drops out of the ranking for every peptide alike.
  A gene the supplied table does not cover is a different case, below.

Also per peptide: `ms_bias_gap` (`p_bind` minus MHCflurry's processing score —
a wide gap means the instrument, not the biology, is the likely reason it has
not been seen) and `tesla_gate` (affinity < 34 nM and TPM > 33, the empirical
presentation thresholds from Wells et al., *Cell* 2020; a flag, never folded
into the score).

### When a gene's abundance is unknown

A gene map and a transcript table are usually built against different HGNC
releases, so a current symbol in the gene map can be absent from the table
while the same gene sits there under a previous symbol. Lookups therefore go
through HGNC symbol history (`data/gene_aliases.tsv`, rebuilt by
`scripts/fetch_gene_aliases.py`), and a run reports every symbol it had to
translate.

A symbol that still cannot be placed has an unknown abundance, and the tool
does not invent one. `expression_weight` and `blind_spot_score` are left
**empty**, the row is not ranked, and a `WARNING` naming the count and the
symbols goes to stderr. Those rows are written at the end of the output rather
than dropped, and `--top` applies to the ranked rows only.

This matters because `blind_spot_score` multiplies by `expression_weight`.
Filling an unknown with 1 promotes a gene you know nothing about as hard as a
maximally expressed one, which is the worst failure mode for a synthesis
panel; filling it with 0 buries it as though it were silent. Versions up to
and including v1.2.0 filled it with 1 — see the changelog.

### The 100 TPM ceiling

`expression_weight` saturates at 100 TPM by default, so a gene at 100 TPM and
one at 5,000 TPM score alike. That is a real loss: a meaningful share of a
typical candidate set sits at or above the cap, all tied at exactly 1.0, and
those are the well-expressed genes a panel draws most of its candidates from.

`--expression-cap none` removes the ceiling and uses
`log1p(tpm) / log1p(denominator)` instead. This **changes the ranking**, which
is the point: above the old ceiling, abundance starts counting again.

`--expression-denominator` says what normalises it: `table-max` (the default,
the highest TPM in `--transcripts`), `p999` (its 99.9th percentile, less
exposed to one outlier gene), or a number. All three are properties of the
transcript table rather than of the candidate list, so the column means the
same thing in every run against that table, and the value used is printed and
written to an `expression_denominator` column.

The denominator must never come from the scored peptides. The ranking inside
one run would be unaffected, since every peptide is scaled by the same
constant, but the column would become a property of whichever candidates were
in the batch: the same gene would score differently in two runs, and anyone
diffing two panels would be reading an artefact. Note that `table-max` is only
sufficient while every run sees the *same* table — if you score one group at a
time against that group's own subsetted table, compute a number once over the
whole input and pass it explicitly.

Default behaviour is unchanged. With no `--expression-cap`, output is
byte-identical to v1.2.2 and carries no extra column.

### Flanking sequence

`--flanks` takes a TSV with columns `peptide`, `n_flank`, `c_flank`: the
residues on either side of each peptide in its source protein or ORF. Given
them, MHCflurry uses its with-flanks antigen-processing model, so
`processing_score` reflects whether the peptide can be cut out at all rather
than only whether it binds.

Peptides are scored in two batches, and **both** flanks must be known to use
the with-flanks model — see guardrail 7 for why a half-known flank is as
misleading as none. A peptide with one flank or neither is scored without
flanks and its `processing_score` is identical to what a no-flanks run gives
it.

## What this is, and is not

| Claim | Status |
| --- | --- |
| Composition predicts MS recovery of presented peptides | 5-fold out-of-fold AUC **[withheld]** (95% CI [withheld]–[withheld]), n = 3,462. The 69-feature logistic model alone: [withheld] |
| That transfers to independent material | held-out melanoma elution AUC **[withheld]** (95% CI [withheld]–[withheld]), n = 623. Logistic alone: [withheld]; paired ΔAUC [withheld] (95% CI [withheld] to [withheld]) |
| Predicts immunogenicity | **No** — AUC **[withheld]** (95% CI [withheld]–[withheld]) with the abundance term, [withheld] ([withheld]–[withheld]) without it |

Independent contingency on the held-out set: cysteine-containing peptides
eluted at 4.4% (n=137) against 25.9% without cysteine (n=915).

`blind_spot_score` is a triage ranking for ordering a synthesis panel. It is
not a calibrated probability, and it is not an immunogenicity call.

## Guardrails

These are the methodological mistakes this tool exists to avoid. They are
repeated in `SKILL.md` so an agent using it sees them.

1. **Never use MHCflurry's `presentation_score` or `processing_score` as the
   presence probability.** They are trained to separate MS-detected ligands
   from undetected peptides. Scoring candidates with them and then asking
   which ones the peptidome missed is circular. Use the affinity output. Same
   for NetMHCpan EL mode — use BA.
2. **Do not add peptide composition as a feature to any model whose label
   comes from MS detection.** Composition encodes the instrument. In the pilot
   behind this tool, a composition-only control reached AUC [withheld] on an
   MS-derived label under random cross-validation and collapsed to [withheld] under
   a study-disjoint split. It was fitting detectability.
3. **Do not claim immunogenicity.** Seven standard binding/immunogenicity
   predictors reach AUC only [withheld]–[withheld] on the independent ITSNdb benchmark. If
   immunogenicity is wanted, attach PRIME 2.0 as a weak prior and say so.
   Agretopicity is undefined for non-canonical ligands, which have no
   wild-type counterpart; foreignness still applies.
4. **Cross-validate by study and by source gene, never at random,** if you fit
   anything new on curated immunology data. Positives and negatives come from
   different papers, and random CV reads that group structure as signal.
5. **Check whether your candidate set is pre-selected on a feature** before
   using that feature. Genes taken to T cell assays have median 19.4 TPM
   against [withheld] transcriptome-wide (Mann-Whitney p = 9.4e-71), so expression
   cannot be validated as a predictor on curated sets alone.
6. **A high-ranking peptide is a hypothesis, not a finding.**
7. **If you ever pass flanking sequence to MHCflurry, never pass empty strings
   for the peptides that have none.** An absent flank and an empty-string
   flank are different inputs: MHCflurry selects a different processing model
   for each, and the empty string inflates `processing_score` — measured on
   this tool's own test peptides, by up to five-fold, while genuine flanks
   land near the no-flank values. So the empty string is not a neutral
   placeholder, it is a wrong answer. Since `ms_bias_gap` is `p_bind` minus
   `processing_score`, that inflation lands straight in the output. Split the
   candidates into a with-context batch and a no-context batch and score each
   with the model that fits.

   A **partly** known flank is the same trap: a peptide given a real n-flank
   and an empty c-flank is inflated just as badly. So the batch test is
   whether **both** flanks are known, not whether either is —
   `all(flanks.get(p, ("", "")))`, never `any(...)`. Anything partial belongs
   in the no-context batch, and the count of partial cases is worth
   reporting, because it is the caller's data that is incomplete.

   `--flanks` does this: it requires both flanks and routes everything
   else down the no-flank path. With no `--flanks`, no flank is ever passed.

## Reading the output

Sorted by `blind_spot_score`, highest first. The top of a typical list is
dominated by cysteine-containing and hydrophobic peptides from well-expressed
genes. That is the model working, not a bug — those are precisely the peptides
standard acquisition loses. Sort by `ms_bias_gap` for the peptides whose
absence is most clearly an instrument artefact rather than absent biology.

Any rows whose source gene has no abundance data come last, unranked, with
`expression_weight` and `blind_spot_score` empty. Read the stderr `WARNING`
that names them before you treat the file as a complete ranking.

## Independent validation protocol

Designed to be run by someone (or some agent) who has not seen this work, in a
clean environment, without access to the project it came from.

```bash
# 1. clean clone, clean venv
git clone https://github.com/<you>/rare-ligand-presence.git
cd rare-ligand-presence
python -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt
mhcflurry-downloads fetch models_class1_presentation

# 2. self test - 28 checks, no network
python scripts/selftest.py

# 3. score the shipped benchmark: 280 A*02:01 melanoma peptides
#    that no melanoma peptidome ever eluted
python -m rareligand.cli \
  --alleles     "HLA-A*02:01" \
  --peptides    testdata/melanoma_a0201_candidates.txt \
  --gene-map    testdata/melanoma_a0201_genemap.tsv \
  --transcripts testdata/melanoma_skcm_tpm.tsv \
  --out         /tmp/validate.tsv

# 4. reproduce the documented negative result
python scripts/validate_immunogenicity.py \
  /tmp/validate.tsv testdata/melanoma_a0201_truth.tsv
```

`testdata/melanoma_skcm_tpm.tsv` is TCGA-SKCM median TPM for the 117 source
genes in the benchmark, so step 3 exercises all three score terms. Drop
`--transcripts` and the abundance term is 1 throughout; the immunogenicity AUC
then comes out at [withheld] (95% CI [withheld]–[withheld]) instead of [withheld] — at or barely
above chance either way, which is the point.

### What a validator should check, and what to expect

| Check | Expected |
| --- | --- |
| `selftest.py` | 28/28 passed |
| Reported detectability out-of-fold AUC | [withheld], 95% CI [withheld]–[withheld], n = 3,462 (ensemble); [withheld] logistic alone |
| `ILWIFSIYL` (KDELR2) `p_detect` | [withheld] — low; this is a real TIL-recognised epitope that standard MS does not see |
| `ILWIFSIYL` MHCflurry affinity | 19.25 nM, the best in the test set, with the *worst* processing score ([withheld]) — the exact dissociation the tool is built on |
| `CLWYFLPTL` `p_detect` | [withheld] — lower still (cysteine) |
| `KVAELVHFL` `p_detect` | [withheld] — higher; an easily detected peptide |
| Output row count | matches input, sorted descending by `blind_spot_score` |
| `validate_immunogenicity.py` AUC | **[withheld] (95% CI [withheld]–[withheld]) with abundance, [withheld] ([withheld]–[withheld]) without** |

**That last row is the one to read carefully.** `testdata/melanoma_a0201_truth.tsv`
carries T cell assay outcomes (137 immunogenic, 143 not), and the score does
*not* usefully rank them: AUC [withheld], 95% CI [withheld]–[withheld], and [withheld] ([withheld]–[withheld])
without the abundance term. A lower bound of [withheld] on 280 peptides is a
documented property
of this tool, not a failure of it. The tool claims presence, not immunogenicity. A validator who concludes
"this doesn't predict immunogenicity" has reproduced the documented result and
should report it as a pass on that row.

What a validator genuinely cannot check from this repository alone: whether
`blind_spot_score` prospectively enriches for ligands recoverable by a
sensitive method. That needs a wet-lab arm — synthesise the top N, run
targeted MS or multimer staining, count hits against a composition-matched
control panel. Nothing computational closes that gap, and no amount of
cross-validation substitutes for it.

### Honest provenance of the number

The detectability label comes from curated public records (IEDB/CEDAR), so
"never eluted" means "no deposited elution record", which is a lower bound on
what MS can see, not a proof of invisibility. The external validation set
(n = 623) was held out by study, not merely by peptide, so the [withheld] is not a
within-study leak. Both figures are recomputable from the shipped
`data/detectability_train.tsv` with `scripts/train_detectability.py`.

## Repository layout

```
SKILL.md                      agent-facing instructions (Claude skill)
README.md                     this file
rareligand/cli.py             single entry point, three input modes
rareligand/detectability.py   pure-Python p_detect scoring, ensemble glue
rareligand/candidates.py      transcript -> peptide tiling
rareligand/score.py           p_bind, expression weight, MHCflurry call
rareligand/seqnet.py          sequence CNN forward pass, numpy only
rareligand/genes.py           gene symbol lookup through HGNC symbol history
data/detectability_model.json fitted logistic model, bundled
data/seqnet_model.json        exported CNN weights, 3 seeds (368 kB)
data/detectability_train.tsv  3,462-peptide training table
data/gene_aliases.tsv         HGNC previous and alias symbols (0.7 MB)
scripts/selftest.py           28 checks, offline
scripts/validate_immunogenicity.py  reproduces the documented negative result
scripts/fetch_proteome.py     UniProt human reference proteome
scripts/fetch_gene_aliases.py rebuild data/gene_aliases.tsv from HGNC
scripts/pull_detectability.py rebuild the training table from IEDB
scripts/train_detectability.py refit the logistic model (needs scikit-learn)
scripts/train_seqnet.py       retrain and re-export the CNN (needs PyTorch)
testdata/                     280-peptide A*02:01 benchmark, gene map,
                              TCGA-SKCM TPM table, truth table
```

## Using it as a Claude skill

The repository root is a valid skill directory: `SKILL.md` at the top, with
`scripts/` and `data/` beside it. To use it in Claude, zip the repository and
upload it under **Settings → Capabilities → Skills**, or point a Claude Code
session at the cloned directory — Claude Code reads `SKILL.md` from a skill
folder placed in `~/.claude/skills/rare-ligand-presence/`.

```bash
# Claude Code, local
git clone https://github.com/<you>/rare-ligand-presence.git \
  ~/.claude/skills/rare-ligand-presence
```

```bash
# claude.ai upload bundle
cd .. && zip -r rare-ligand-presence.zip rare-ligand-presence \
  -x '*.git*' -x '*__pycache__*' -x '*proteome*'
```

A skill on claude.ai has no MHCflurry and no network, so the agent there can
read `SKILL.md`, build the command and interpret output, but the scoring run
itself needs an environment with the package installed — Claude Code, or your
own shell.

## Sources for the numbers

- Wells et al., *Cell* 2020, 183:818–834 (TESLA). PMID 33038342. Presentation
  thresholds affinity < 34 nM, abundance > 33 TPM, stability > 1.4 h filtered
  93% of non-immunogenic peptides while keeping 55% of immunogenic ones
  (p = 3.7e-8, n = 286). Agretopicity/foreignness enriched immunogenic pMHC at
  odds ratio 14.3 (p = [withheld], n = 29).
- Wickström et al., *Front Immunol* 2019 — synthetic-peptide design showing
  TIL-recognised epitopes that standard immunopeptidomics does not recover.
- Gfeller lab, PRIME 2.0 / MixMHCpred 2.2, *Cell Systems* 2023.
- ITSNdb independent benchmark: seven predictors, AUC [withheld]–[withheld].
- IEDB / CEDAR query API for elution and T cell assay records.
- MHCflurry 2.x, `Class1PresentationPredictor`.

## Changelog

**1.3.0** — Two optional additions, both off by default.

`--expression-cap none` removes the 100 TPM ceiling on the abundance term and
normalises by `--expression-denominator` instead. The ceiling flattened the
top of the range, tying every gene at or above it at exactly 1.0. Removing it
changes the ranking, which is the intent. The denominator is `table-max`,
`p999` or a number, always a property of the transcript table and never of the
scored peptides, and the value used is printed and written to an
`expression_denominator` column, since an uncapped weight is meaningless
without the constant it was divided by.

`--flanks` supplies the residues on either side of each peptide, so MHCflurry
uses its with-flanks antigen-processing model. Peptides are scored in two
batches and **both** flanks must be known to take the with-flanks path; see
guardrail 7. Verified: partial-flank and no-flank peptides come out with
`processing_score` identical to a no-flanks run, and only both-flanks peptides
move.

Default behaviour is untouched. With neither flag, output is byte-identical to
v1.2.2 with no extra column, checked against it directly.

**1.2.2** — `read_peptide_list` now names the input lines it skips instead of
only counting them; the usual cause is a selenocysteine (U) peptide, which
MHCflurry cannot score. New guardrail 7 records a trap: an absent flanking
sequence and an empty-string one are different inputs to MHCflurry, and the
empty string inflates `processing_score`, which feeds `ms_bias_gap`. A partly
known flank is the same trap, so the guardrail tests that both flanks are
known rather than that either is. No scoring behaviour changed; the shipped
tool passes no flanks.

**1.2.1** — Bug fix in the abundance term. `expression_weight` returned
**1.0**, the maximum, for a gene absent from the transcript table, so a gene
with no abundance data was promoted in `blind_spot_score` as hard as a
maximally expressed one. The neutral-1.0 fallback belongs only to the case
where no transcript table is supplied at all, which `cli.py` already handled
separately. It now returns `None`, the row is written unranked with
`expression_weight` and `blind_spot_score` empty, and a `WARNING` names the
symbols. The output had also been internally inconsistent about these rows,
writing a blank `tpm` beside an `expression_weight` of 1.0.

Most such genes turned out to be symbol drift rather than missing biology, so
lookups now go through HGNC symbol history (`data/gene_aliases.tsv`), which
resolves most of them to a real TPM. Effect on the published figures:
[withheld]. No `p_detect` figure moves.

**1.2.0** — `p_detect` is now an ensemble: the 69-feature logistic model and a
small sequence CNN, combined as the mean of their logits and recalibrated by a
Platt layer fitted out of fold. The CNN sees only the anchor-aligned one-hot
peptide plus the nine global descriptors, so it learns the motif rather than
reading a hand-coded summary of it, and its scores correlate just [withheld] with the
logistic's. Out-of-fold AUC [withheld] → **[withheld]**; held-out melanoma [withheld] →
**[withheld]**, a paired ΔAUC of [withheld] (95% CI [withheld] to [withheld]), which is the
comparison that matters because it is on peptides from studies the model never
saw. Four combination rules were tested and the mean logit won; rank averaging
reached [withheld] externally but cannot score a single peptide. Three alternatives
were rejected: an MLP on the same 69 features gained [withheld] internally and
nothing externally, a CNN on sequence alone gained nothing internally, and
sklearn's MLP gained nothing either way. Gene-disjoint folds give [withheld] against
[withheld] random for the MLP, so none of this is leakage. The CNN weights are
exported to numpy, so `requirements.txt` is unchanged; `--no-seqnet` scores with
the logistic model alone. The immunogenicity result moved from [withheld] to [withheld]
(95% CI [withheld]–[withheld]) and is still not a basis for ranking immunogenicity.

**1.1.0** — the detectability model gained one-hot features for the residues at
P1, P2 and the C-terminus, taking cross-validated AUC from [withheld] to [withheld] and
held-out melanoma AUC from [withheld] to [withheld] (paired ΔAUC [withheld], 95% CI [withheld] to
[withheld]). Checked against the alternative explanation: the gain survives
conditioning on the restricting allele ([withheld], 95% CI [withheld] to [withheld]) and
holds within HLA-A\*02:01 alone, so it is ionisation and fragmentation chemistry
rather than MHC anchor motifs leaking database coverage bias. Ten alternative
model classes were tested; tree ensembles won internally by [withheld] and lost that
margin externally ([withheld], 95% CI −[withheld] to [withheld]), so the model stays logistic.
Gene-disjoint cross-validation matches random, so nothing leaks through source
protein. Self test is now 13 checks.

**1.[withheld]** — first release.
