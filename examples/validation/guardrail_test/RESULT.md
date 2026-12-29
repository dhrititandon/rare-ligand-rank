# Should `processing_score` get weight in the score?

Prompted by arm 1 of the validation next door: MHCflurry's `processing_score`
ordered `QFIDSSWYL`, the peptide that worked, above `LQFIDSSWYL`, a peptide
the paper tested and found negative, while `p_bind` ordered them the other way
round. That is one peptide. This is the test that decides it.

**Answer: no. Raising the weight on processing buys accuracy on the ligands
mass spectrometry already finds, and pays for it on the ones it misses — which
are the only ones this tool exists to rank.**

## The test

Guardrail 1 forbids `processing_score` as a presence probability, because it
is trained to separate MS-detected ligands from undetected peptides, which is
circular for a tool asking what the peptidome missed. That is an argument, not
a measurement. The detectability training set turns it into one:

- 3,462 peptides that a positive class-I T cell assay proves are **presented**;
- of those, **1,050 were recovered by MS** and **2,412 were not**.

Both strata are presented. So if `processing_score` carries presentation
signal, it should separate presented peptides from decoys about equally well
in both. If it is largely an MS-detection proxy, its advantage will sit in the
recovered stratum.

Decoys are 10,386 peptides sampled from the UniProt human reference proteome,
matched 3:1 to the length distribution of the presented set, seed 7731.
Everything was scored in one run on a six-allele common panel (A\*02:01,
A\*01:01, A\*03:01, A\*24:02, B\*07:02, B\*44:02), best allele per peptide.

## Result

AUC for separating presented peptides from decoys, with 2,000-sample bootstrap
intervals:

| score | MS-recovered (n=1,050) | MS-missed (n=2,412) | gap |
| --- | --- | --- | --- |
| `p_bind` (affinity, what the tool uses) | 0.931 (0.923–0.939) | **0.825** (0.816–0.834) | 0.106 |
| `processing_score` | 0.907 (0.898–0.917) | **0.694** (0.683–0.705) | 0.213 |
| `presentation_score` | 0.954 (0.948–0.960) | 0.840 (0.831–0.848) | 0.114 |

On MS-recovered ligands the two are close, 0.931 against 0.907. On MS-missed
ligands affinity holds at 0.825 while processing falls to 0.694, and the
intervals are nowhere near touching. Processing's stratum gap is twice
affinity's. That is the shape guardrail 1 predicts.

Weighting the two geometrically, `score_w = p_bind^(1-w) · processing^w`:

| w | MS-recovered | MS-missed |
| --- | --- | --- |
| 0.0 (current) | 0.931 | 0.825 |
| 0.1 | 0.940 | 0.826 |
| 0.2 | 0.944 | 0.824 |
| 0.3 | 0.947 | 0.819 |
| 0.4 | 0.948 | 0.811 |
| 0.5 | 0.947 | 0.799 |
| 0.7 | 0.938 | 0.763 |
| 1.0 | 0.907 | 0.694 |

MS-recovered AUC climbs to 0.948 at w = 0.4. MS-missed AUC is flat to w ≈ 0.1
and falls monotonically after. There is no weight that helps the population
the tool is for. The guardrail stays.

## What this test cannot tell you

- **The decoys are random self peptides**, most of which are not binders, so a
  large part of every AUC in the table is binder against non-binder rather
  than anything subtler. The comparison between columns is the result here;
  the absolute values are not a performance claim.
- **The restricting allele of each presented peptide is unknown.** Taking the
  best of a six-allele panel adds noise, equally to both strata.
- **The strata come from the same MS-detection labels the detectability model
  was fitted on.** `p_detect` is therefore excluded from the sweep — only
  `p_bind` and `processing_score` appear in it. The strata are still a fair
  instrument for testing `processing_score`, which was fitted elsewhere, on
  MHCflurry's own training data.
- **It says nothing about immunogenicity**, and `QFIDSSWYL` versus
  `LQFIDSSWYL` was an immunogenicity result. Processing getting that pair
  right is not evidence it would get the next one right.

## A correction

An earlier reading of the DEK-AFF2 miss blamed HLA-C coverage, on the grounds
that the C locus is the thinnest part of any class-I predictor's training
data. Scoring this same set on a C-only panel (C\*04:01, C\*12:03, C\*07:01)
against an A/B panel of comparable size (B\*35:01, B\*38:01, A\*26:01) gives
MS-missed AUC 0.699 for C and 0.640 for A/B — if anything the other way round.
But both are far below the 0.825 of the common six-allele panel, which says
the comparison is dominated by whether the panel happens to contain each
peptide's true restricting allele, not by locus quality. **The test is too
confounded to support either reading, so the C-locus explanation for that miss
should be treated as unverified.** Settling it needs a presented set with
known class-I restriction, stratified by locus.

## Reproducing

`analyse.py` reads `labels.tsv` (the presented/decoy labels and MS stratum)
and `scored.tsv` (the tool's own output, trimmed to the columns used) and
prints both tables.

```bash
../../../.venv/bin/python analyse.py
```

To rebuild from scratch, sample the decoys with `make_background.py` in the
parent directory at length 8–11 and score the union with
`rareligand.cli --peptides`, as above.
