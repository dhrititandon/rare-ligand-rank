---
name: rare-ligand-presence
description: Rank peptides likely presented on HLA but invisible to standard immunopeptidomics, from an MHC allele list plus transcript abundance and/or an existing peptidome. Use for rare and non-canonical ligand discovery in any tumour type.
---

# Rare ligand presence scoring

Rank candidate peptides by how likely they are **presented but invisible to
standard immunopeptidomics**. Tumour-agnostic and allele-agnostic. Use it when
someone has a peptidome that cannot see rare ligands and wants to know which
ligands are there anyway, as a panel for targeted MS or a sensitive assay.

This skill is self-contained: the fitted model ships with it in
`data/detectability_model.json`. Everything below runs from the skill's own
directory, referred to as `$SKILL` from here on. Read `README.md` in that
directory for the longer version.

## Before anything else

Run the self test. It takes about a minute, touches no network, and tells you
exactly what is missing if something is.

```bash
cd $SKILL && python scripts/selftest.py
```

If MHCflurry is missing:

```bash
pip install -r $SKILL/requirements.txt
mhcflurry-downloads fetch models_class1_presentation
```

## The score

```
blind_spot_score = p_bind x (1 - p_detect) x expression_weight
```

- `p_bind` — MHCflurry binding affinity percentile, trained on binding assays.
- `p_detect` — P(MS recovers it | it is presented), from peptide composition
  and the residues at P1, P2 and the C-terminus. Trained on 3,462 peptides a
  positive class-I T cell assay proves are presented, labelled by whether any
  class-I elution record recovered them. Both classes are presented, so the
  model isolates detection, not biology. The terminal-residue terms are MS
  chemistry, not the MHC anchor motif: the gain survives conditioning on the
  restricting allele and holds within HLA-A*02:01 alone.
- `expression_weight` — log-scaled transcript TPM of the source gene, capped
  at 100. It is 1 for every peptide when no transcript table is supplied, and
  the run says so. A gene that *is* missing from a supplied table is a
  different case: its abundance is unknown, so `expression_weight` and
  `blind_spot_score` are left empty and the row is not ranked. Symbols are
  first retried through HGNC symbol history, so PHB1 finds PHB and SKIC8 finds
  WDR61 rather than falling through as unknown. The 100 TPM ceiling means a
  gene at 100 and one at 5,000 TPM score alike; `--expression-cap none` keeps
  the whole range, normalised by `--expression-denominator` (`table-max`,
  `p999` or a number, always from the transcript table and never from the
  scored peptides, and recorded in an `expression_denominator` column). That
  changes the ranking by design. Say so when you pass it, because every
  published figure for this tool was measured with the cap at 100.

Also reported per peptide: `ms_bias_gap` (`p_bind` minus MHCflurry's
processing score — a wide gap means the peptidome, not the biology, is why it
has not been seen), and `tesla_gate` (affinity < 34 nM and TPM > 33, the
empirical presentation thresholds from Wells et al., Cell 2020, reported as a
flag and never folded into the score).

## Inputs

**An MHC allele list is always required.** Everything else depends on what the
user has. Ask which of the three they have before running; do not guess.

| They have | Command shape |
| --- | --- |
| Transcripts only | `--transcripts expr.tsv --proteome human.fasta.gz` |
| Transcripts and their own peptidome | add `--peptidome seen.txt --exclude-seen` |
| A candidate peptide list already | `--peptides candidates.txt` |

```bash
python -m rareligand.cli \
  --alleles     "HLA-A*02:01,HLA-A*03:01,HLA-B*07:02" \
  --transcripts expression.tsv \
  --proteome    proteome/human.fasta.gz \
  --peptidome   already_seen.txt --exclude-seen \
  --out         scored.tsv
```

Run from `$SKILL`, or add it to `PYTHONPATH`.

- `--alleles` takes a comma-separated list in MHCflurry nomenclature, or a
  path to a file with one allele per line. Any class-I allele MHCflurry
  supports works; there is nothing A\*02:01-specific in the skill.
- `--transcripts` is a TSV with columns `gene_symbol` and `tpm`.
- `--proteome` is a UniProt-style FASTA with `GN=` in the headers. Fetch it
  with `python scripts/fetch_proteome.py proteome/human.fasta.gz`. It is not
  committed to the repository.
- `--peptides` is one 8–11mer per line.
- `--peptidome` is one peptide per line: what their own MS already recovered.
  Without `--exclude-seen` those peptides are kept and flagged in the
  `seen_in_peptidome` column.
- `--top-genes` (default 200) caps how many of the most abundant genes are
  tiled. Runtime is roughly linear in it: MHCflurry does about 1,400
  peptides a second, and one gene yields roughly 500 nine-mers. Say the
  expected runtime before starting a large run.
- `--lengths` (default `9`) sets which k-mers are tiled. `8,9,10,11` is the
  full class-I range and roughly quadruples the work.

## Report these limits every time

Put them in the summary you give the user, not only when asked. The tool
prints them too.

| Claim | Status |
| --- | --- |
| Composition predicts MS recovery of presented peptides | 5-fold out-of-fold AUC [withheld] (95% CI [withheld]–[withheld]), n = 3,462; logistic alone [withheld] |
| Transfers to independent material | Held-out melanoma elution AUC [withheld] (95% CI [withheld]–[withheld]), n = 623; logistic alone [withheld] |
| Predicts immunogenicity | **No** — AUC [withheld] (95% CI [withheld]–[withheld]) with abundance, [withheld] ([withheld]–[withheld]) without. At or barely above chance on 280 peptides |

`blind_spot_score` is a triage ranking for ordering a synthesis panel, not a
calibrated probability and not an immunogenicity call. If no transcript table
was given, say plainly that the abundance term contributed nothing.

## Guardrails

- **Never use MHCflurry's `presentation_score` or `processing_score` as the
  presence probability.** They are trained to separate MS-detected ligands
  from undetected ones, so scoring candidates with them and then asking which
  the peptidome missed is circular. Use the affinity output. The same applies
  to NetMHCpan's EL mode; use BA.
- **Do not add peptide composition as a feature to any model whose label comes
  from MS detection.** Composition encodes the instrument. A composition-only
  control reached AUC [withheld] on an MS-derived label under random
  cross-validation and collapsed to [withheld] under a study-disjoint split — it
  was fitting detectability.
- **Do not claim immunogenicity.** If the user wants it, attach PRIME 2.0 as a
  weak prior and say so: seven standard predictors reach AUC [withheld]–[withheld] on the
  independent ITSNdb benchmark. Agretopicity is undefined for non-canonical
  ligands, which have no wild-type counterpart; foreignness still applies.
- **Cross-validate by study and by source gene, never at random,** if fitting
  anything new on curated immunology data. Positives and negatives come from
  different papers, and random cross-validation reads that group structure as
  signal.
- **Check whether the candidate set is pre-selected on a feature** before
  using that feature. Genes taken to T cell assays have median 19.4 TPM
  against [withheld] transcriptome-wide, so expression cannot be validated as a
  predictor on curated sets alone.
- **A high-ranking peptide is a hypothesis, not a finding.**
- **Never pass empty-string flanks to MHCflurry for peptides that have none.**
  An absent flank and an empty-string flank select different processing
  models, and the empty string inflates `processing_score`, which feeds
  `ms_bias_gap`. Batch with-context and no-context peptides separately, and
  test whether **both** flanks are known, not whether either is: a real
  n-flank with an empty c-flank is inflated just as badly. Use `all(...)`,
  never `any(...)`; anything partial belongs in the no-context batch. The
  `--flanks` does this for you; with no `--flanks`, no flank is ever passed. The output is a
  list to synthesise and test by targeted MS, not a list of ligands.

## Interpreting the output

Sorted by `blind_spot_score`, highest first. The top of a typical list is
dominated by cysteine-containing and hydrophobic peptides from well-expressed
genes — that is the model working, not a bug, because those are exactly the
peptides standard acquisition loses. Point the user at `ms_bias_gap` for the
peptides whose absence is most clearly an instrument artefact.

Rows whose source gene has no abundance data come last, unranked, with
`expression_weight` and `blind_spot_score` empty. Read the stderr `WARNING`
naming them before presenting the file as a complete ranking, and tell the
user which genes were dropped rather than quietly leaving them out.

## Improving it

In rough order of value:

1. Add binding stability (NetMHCstabpan, academic licence). TESLA found
   stability independently predictive and it is the parameter most often left
   out; a 2026 mouse study found measured stability tracked in vivo
   immunogenicity better than predicted affinity.
2. Retrain `p_detect` on the user's own matched panel rather than the curated
   proxy: synthesise a defined set, confirm presentation independently, label
   by what the instrument returns. That is the Wickström design (Front Immunol
   2019). `scripts/train_detectability.py` refits from any table with
   `peptide` and `ms_detected` columns.
3. Use Ribo-seq evidence rather than transcript abundance when nominating
   non-canonical candidates. Transcript TPM does not say whether an ORF is
   translated; about [withheld]% of Ribo-seq-supported human ncORFs have ever
   appeared in an immunopeptidome, and that gap is the target population.
   Feed the translated ORFs in as a FASTA via `--proteome`.
4. Fix the bench side too: 10 mM iodoacetamide in the lysis buffer gives
   roughly 5x detection of cysteine-containing HLA peptides. Part of the blind
   spot is sample prep, and cysteine is this model's single largest penalty
   term.

## Validating it

```bash
python $SKILL/scripts/selftest.py                  # 13 checks, offline
python -m rareligand.cli --alleles "HLA-A*02:01" \
  --peptides    $SKILL/testdata/melanoma_a0201_candidates.txt \
  --gene-map    $SKILL/testdata/melanoma_a0201_genemap.tsv \
  --transcripts $SKILL/testdata/melanoma_skcm_tpm.tsv \
  --out /tmp/validate.tsv
python $SKILL/scripts/validate_immunogenicity.py \
  /tmp/validate.tsv $SKILL/testdata/melanoma_a0201_truth.tsv
```

The last command is expected to report AUC near [withheld] with an interval crossing
[withheld]. That is a **pass**, not a failure: the tool claims presence, not
immunogenicity. Tell the user that explicitly if they ask you to validate it.
