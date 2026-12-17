# Third-party components, licences and what you must cite

Read this before the repository goes public and before anything built with it
goes into a paper. Two entries need action rather than acknowledgement, and
they are marked **ACTION**.

## Bundled in this repository

### ProteaSMM matrices — `processing/data/proteasmm.json`

Position-specific scoring matrices for proteasomal cleavage, a matched
constitutive / immunoproteasome pair.

- **Source of the values:** Tenzer S, Peters B, Bulik S, et al. *Modeling the
  MHC class I pathway by combining predictions of proteasomal cleavage, TAP
  transport and MHC class I binding.* Cell Mol Life Sci 2005;62:1025–37.
- **Source of this copy:** epytope (Kohlbacher lab), BSD-3-Clause. The licence
  text is in `processing/data/epytope_LICENSE.txt`.
- **Relationship between the two:** epytope's copy is the published figure-1
  matrices reparameterised so that alanine is zero in each column, with the
  shift folded into the offset. That is mathematically equivalent and leaves
  window scores unchanged.
- **Cite:** Tenzer et al. for the values, epytope for the implementation.

### NetCleave numpy port — `processing/netcleave_np.py`

A dependency-free reimplementation of NetCleave's forward pass, so the
cleavage score can be computed without TensorFlow. The weights are **not**
bundled; you supply your own NetCleave checkout with `--netcleave-repo`.

- **Cite:** Amengual-Rigo P, Guallar V. *NetCleave: an open-source algorithm
  for predicting C-terminal antigen processing for MHC-I and MHC-II.* Sci Rep
  2021;11:13126.
- **ACTION — licence.** NetCleave is described as MIT on the BSC page but the
  repository ships no LICENSE file. Email the authors for written
  confirmation before publishing work built on it. This port is why the
  question arises even though no NetCleave weights are redistributed here.

### Signal-peptide model — `processing/signalp_free/`

Fitted here on UniProt's own human signal-peptide annotations, because
SignalP 6.0 and Phobius both require an academic licence that cannot be passed
on with a tool, and DeepSig pins a Python and TensorFlow that no longer
install. Emits SignalP 6.0's output format so real SignalP output is a
drop-in replacement.

- Training annotations come from UniProt, CC BY 4.0.
- Performance figures and their limits are in
  `processing/signalp_free/README.md`. Do not quote the short-protein number
  as accuracy on lincRNA microproteins.

### UniProt signal-peptide and transmembrane table — `processing/up_sig.tsv.gz`

Derived from UniProt annotations, CC BY 4.0. Cite The UniProt Consortium.

### Gene alias table — `tool/data/gene_aliases.tsv`

Symbol synonyms for joining expression tables to the proteome.

## Fetched at setup, not bundled

### MHCflurry 2.0

Installed and its models downloaded by `setup.sh`, so nothing of it is
redistributed here. Apache-2.0.

- **Cite:** O'Donnell TJ, Rubinsteyn A, Laserson U. *MHCflurry 2.0:
  Improved pan-allele prediction of MHC class I-presented peptides by
  incorporating antigen processing.* Cell Syst 2020;11:42–48.e7.

## The fitted models in this repository

`tool/data/detectability_model.json` and `tool/data/seqnet_model.json` are the
logistic regression and the sequence CNN. `tool/data/detectability_train.tsv`
is the training table they were fitted on.

- **ACTION — decide before making the repository public.** Publishing these
  publishes the model weights and the training peptides. Whether that is
  appropriate depends on the terms of the peptidome datasets the training
  table was assembled from, and on whether you intend the models to precede
  your own publication. The performance figures are already withheld from the
  model JSONs, which is not the same as the weights being withheld.
- A private repository avoids the question entirely until you have decided.

## What is deliberately absent

- **NetChop 3.1.** Not used and not needed. Its 20S and C-term networks differ
  in both proteasome form and training data, so their difference confounds the
  two; the ProteaSMM pair is digest-trained throughout. No DTU licence is
  required to run anything here.
- **A TAP transport term.** The third independent step in presentation is not
  modelled, because no usable copy of the published matrix was available and a
  fabricated one would be worse than none. Say so rather than implying
  presentation is fully modelled.
