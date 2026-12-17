# Third-party components, licences and what you must cite

Nothing in this repository requires an academic licence to run. That is a
design constraint, not an accident: every component that would have needed one
was either replaced or left out. Licence states below were checked on
2026-12-17 against each project's own repository, not from memory.

## Summary

| Component | Licence | Bundled here | Restriction that matters |
| --- | --- | --- | --- |
| MHCflurry 2.0 | Apache-2.0 | no, fetched by `setup.sh` | none; commercial use permitted |
| ProteaSMM matrices (via epytope) | BSD-3-Clause | yes | retain the copyright notice, which `processing/data/epytope_LICENSE.txt` does |
| NetCleave | stated open source in the paper, **no licence named** | no, you supply a checkout | fine to run and cite; the licence matters only if you redistribute it — see below |
| UniProt-derived tables | CC BY 4.0 | yes | attribution |
| Signal-peptide model | fitted here from UniProt | yes | attribution, as above |
| numpy, pandas | BSD-3-Clause | no, installed by `setup.sh` | none |

One entry needs a decision rather than an acknowledgement: **your own licence
for this repository**, which does not exist yet. NetCleave needs one question
answered, which does not block use.

## NetCleave: stated open source, no licence named

The authors state in the peer-reviewed paper that the code is open source and
freely available at the repository, in the title, the abstract and the
discussion:

> Amengual-Rigo P, Guallar V. *NetCleave: an open-source algorithm for
> predicting C-terminal antigen processing for MHC-I and MHC-II.* Sci Rep
> 2021;11:13126. https://doi.org/10.1038/s41598-021-92632-y

That is a published statement of intent by the copyright holders, which is a
good deal stronger than a claim on a project web page. Treat the authors'
intent as settled.

What is still missing is **which** open-source licence. The repository
[`pepamengual/NetCleave`](https://github.com/pepamengual/NetCleave) publishes no
LICENSE file, confirmed 2026-12-17, and the paper names no licence either.
"Open source" spans licences with materially different obligations: MIT lets
you fold code into a permissively licensed project, GPL requires the result to
be GPL, and some licences restrict commercial use. Intent to share does not by
itself tell you which of those applies.

What that does and does not affect:

- **Running it: no issue.** The authors say to use it, and nothing of NetCleave
  is redistributed here. `processing/netcleave_np.py` is a reimplementation of
  the published forward pass, and the weights are loaded at run time from your
  own checkout.
- **Academic use and publication: low risk.** Cite the paper. The authors'
  published statement covers the normal academic case.
- **Redistributing their code, or relicensing anything derived from it:** this
  is where the missing licence bites, because the obligations differ by
  licence. If this repository ever vendors NetCleave rather than pointing at a
  checkout, settle the licence first.
- **A reply from the authors naming the licence closes it.** One sentence:
  which licence applies to the repository. Pau Amengual-Rigo and Víctor
  Guallar, Barcelona Supercomputing Center. Worth sending before a manuscript,
  not worth blocking work on.
- **A third-party wrapper** at `Rbbt-Workflows/NetCleave` carries MIT, but a
  wrapper cannot license code it does not own, so it does not answer the
  question.

## What was deliberately avoided, and why

These are the tools a pipeline like this normally depends on. Each one would
have put an academic licence or a manual download between you and a run, so
none of them is used.

- **SignalP 6.0** and **Phobius**. The downloadable SignalP has been
  commercialised and requires accepting licence conditions before the download
  link appears; it cannot be passed on inside a tool. Replaced by the model in
  `processing/signalp_free/`, fitted here on UniProt annotations. Real SignalP
  output is still a drop-in via `--signalp` if you have a licence.
- **DeepSig**, the GPLv3 alternative, pins Python 3.8 and TensorFlow 2.2 and no
  longer installs.
- **NetChop 3.1**, DTU. Not used and not needed. Its 20S and C-term networks
  differ in both proteasome form and training data, so their difference
  confounds the two; the ProteaSMM pair is digest-trained throughout and beats
  NetChop's 20S network across the source paper's test sets. No DTU licence is
  required to run anything here.
- **A TAP transport term.** The third independent step in presentation is not
  modelled, because no usable copy of the published matrix was available and a
  fabricated one would be worse than none. Say so rather than implying
  presentation is fully modelled.
- **TensorFlow.** Not a licence problem, but `netcleave_np.py` removes it as a
  dependency.

## Reference data you supply, not us

No genome, annotation or normals panel is redistributed here; `.gitignore`
excludes them. GENCODE and Ensembl annotations are freely redistributable.
GTEx junction read counts are open-access, and the pipeline uses only those —
not the controlled-access genotype data, which would need dbGaP approval.
Check the terms of any in-house normals panel yourself.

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
- **Licence.** The paper states the code is open source and freely available,
  but names no licence, and the repository publishes no LICENSE file. See
  "NetCleave: stated open source, no licence named" above. Running and citing
  it is fine; the licence matters only for redistribution.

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

## Your own licence, which does not exist yet

There is no LICENSE file at the root of this repository. Until there is, the
default applies: nobody who clones it has permission to use, modify or
redistribute it, whatever the README says. `CITATION.cff` carries FIXMEs for
your name, ORCID and licence choice.

Note that the fitted models and `tool/data/detectability_train.tsv` are
published by any push that makes this repository public. Whether that is
appropriate depends on the terms of the peptidome datasets the training table
was assembled from, and on whether you want the weights out before your own
paper. The performance figures are already withheld from the model JSONs,
which is not the same as the weights being withheld. A private repository
defers the question; it does not answer it.
