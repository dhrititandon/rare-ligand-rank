# Signal peptides without a licence

SignalP needs an academic licence and a manual download, and so does Phobius.
DeepSig is genuinely free (GPLv3) but pins Python 3.8 and TensorFlow 2.2, which
no longer install. So this is a model fitted here on UniProt's own human
signal-peptide annotations: no licence, no registration, nothing for you to
download.

```bash
python sp_predict.py --fasta your_orfs.fasta --out sp_predictions.txt --models .
```

It writes SignalP 6.0's output format, so it feeds the existing
`annotate_processing.py --signalp sp_predictions.txt` with no code change.

## Training data

20,058 reviewed human proteins, 3,565 with an annotated signal peptide.
Negatives deliberately include the 3,719 proteins that have a transmembrane
segment and no signal peptide, because an N-terminal TM helix is the classic
false positive and a model that never sees one will make that mistake freely.

## How good it is

5-fold cross-validated.

| | |
| --- | --- |
| presence, AUC overall | 0.973 |
| presence, AUC against transmembrane-only negatives | 0.937 |
| presence, AUC on proteins under 150 aa | 0.985 |
| cleavage site, exact | 0.753 |
| cleavage site, within ±2 | 0.863 |

| threshold | precision | recall |
| --- | --- | --- |
| 0.5 | 0.85 | 0.83 |
| 0.7 | 0.90 | 0.73 |
| **0.9 (default)** | **0.93** | **0.54** |

**The default is 0.9 on purpose.** In the ranker a signal-peptide call *lifts*
the C-terminal cleavage constraint, which removes a penalty and pushes the row
up. A false positive therefore promotes a candidate you would not otherwise
have looked at, while a miss only leaves it where it already was. The
asymmetry is the reason for the conservative threshold, and it costs you
recall: at 0.9 the model finds about half of real signal peptides.

Worked example on twelve proteins with known answers (`test_sp.txt`): INS, ALB,
EGFR and MUC1 all called, with cleavage sites 24, 18, 24 and 23 — every one
exact. CD74, TP53, ACTB, KRT5 and VEGFA correctly not called. IL6 (0.50),
CALR (0.57) and B2M (0.86) are real signal peptides the model misses at
threshold 0.9. That is the recall figure made concrete: B2M at 0.86 is a
genuine signal peptide sitting just under the line.

## What it gets wrong, and the number that does not transfer

**About 70% of false positives are transmembrane proteins.** Their N-terminal
hydrophobic helix looks like a signal peptide's h-region. This is the same
confusion SignalP has and the one Phobius was built to fix; this model does not
fix it. A positive call on a protein that also has an N-terminal TM helix
should be read as unresolved, not as a signal peptide.

**Do not trust the 0.985 on short proteins.** It is measured on short proteins
that are in reviewed UniProt, which are mostly curated secreted peptides and
hormones — an easy and heavily enriched set. lincRNA ORF microproteins are not
curated, are not enriched for secretion, and are not represented in this
training data at all. The honest expectation there is "worse than any number on
this page", and nothing in these figures tells you how much worse.

That matters because the non-canonical classes are the only place the
signal-peptide gate does anything at all — annotated genes read their flag
straight from UniProt and never touch this model.

## Reproducing

`build.py` assembles the training set from the UniProt TSV and FASTA,
`train.py` fits and cross-validates the presence model, `train_cs.py` the
cleavage-site model. Both write the `.npz` files `sp_predict.py` loads.

## If you would rather use a published tool

DeepSig (Savojardo et al., *Bioinformatics* 2018;34:1690) is GPLv3 and needs no
registration, so it is the one to reach for if its Python 3.8 / TensorFlow 2.2
pinning can be satisfied — a Docker image exists. It will be better than this
model. It is not better enough to be worth blocking on.
