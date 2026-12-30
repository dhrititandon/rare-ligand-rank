# Validation on published, experimentally tested peptides

Worked examples that run the tool against peptides other people have already
taken into the lab, so the ranking can be checked against a known answer
rather than against itself.

Two papers, three arms. One arm the tool gets right, one it gets wrong, and
one is a bulk enrichment check. All three are here, including the miss.

**Scope.** This directory is the *peptide-level* check: given peptides whose
fate is already known, where does the ranking put them? It is deliberately
small and offline — peptide lists, a sampled background, no transcriptome —
so it runs in minutes and can live in the repository. It is not a replication
of any paper's analysis end to end. Full dataset replications, which pull
public RNA-seq and run the whole pipeline, are written up per dataset
elsewhere and are not duplicated here.

Every number below was produced on the commit this directory was added in,
and re-checked afterwards against the merged `main`: the two junction
rankings reproduce byte for byte.

| arm | peptide | evidence in the paper | where the tool puts it |
| --- | --- | --- | --- |
| MYB-NFIB, patient ACC_M9 | `QFIDSSWYL` | dextramer-positive, IFN-γ-positive, HLA-A\*02:01 | **2nd of 20** breakpoint peptides; **1st of 5** 9-mers; 94.0th percentile against self |
| DEK-AFF2, patient MSK-HN1 | `DKESEEEVS` | IFN-γ- and CD137-positive, MHC-I-blockable, HLA-C\*04:01 / C\*12:03 | **17th of 34** breakpoint peptides; 6th of 8 9-mers; 34.0th percentile against self — **a miss** |
| HCT116 lncRNA ligands | 114 peptides | recovered by class-I immunopeptidomics | median 94.5th percentile on `p_bind`, 79.9th on `p_detect` |

## Papers

**Yang, W. *et al.* Immunogenic neoantigens derived from gene fusions
stimulate T cell responses. *Nature Medicine* **25**, 767–775 (2019).**
[doi:10.1038/s41591-019-0434-2](https://doi.org/10.1038/s41591-019-0434-2) ·
PMID 31011208 · PMC6558662. Arms 1 and 2.

**Barczak, W. *et al.* Long non-coding RNA-derived peptides are immunogenic
and drive a potent anti-tumour response. *Nature Communications* **14**, 1078
(2023).**
[doi:10.1038/s41467-023-36826-0](https://doi.org/10.1038/s41467-023-36826-0) ·
PMID 36841868 · PMC9968330. Arm 3.

Both were read through Europe PMC and PubMed Central.

## Why these peptides, and what each arm can and cannot show

The fusion paper is the one that answers the question directly. It reports
human peptides, in patients whose class-I type it gives in full, validated by
T cell assay rather than by prediction. It is also head and neck cancer, so
the fusion class is being tested on the material it was built for.

The lncRNA paper is a weaker test of the same tool, for a reason worth being
explicit about. **The peptides it proves immunogenic are mouse.** The vaccine
cassette, the CD8 response and the tumour-growth delay are all CT26 in BALB/c
on H-2Kd/Ld; the two cassette peptides named in the methods, `RGPSHFSRL` and
`KYLRLHERI`, are mouse sequence. This tool scores human class I, so those
cannot be given a percentile here. What the paper does supply in human is the
HCT116 immunopeptidome: 118 unique lncRNA-derived peptides that class-I
elution actually recovered. Arm 3 uses those. **They are a detectability
positive, not an immunogenicity positive**, and the number in arm 3 should
not be read as the tool predicting immune recognition. Nothing in this tool
does.

## How the candidate sets were built

A fusion neoantigen has a complete, enumerable candidate space: the peptides
that cross the breakpoint, and no others. Both fusion arms use exactly that
space, which is also the set the paper itself screened, so the percentile
answers the question a lab actually faces — of everything this fusion could
have produced, where does the one that worked rank?

The junctions were reconstructed from UniProt and checked against the
sequences the paper reports:

| fusion | N partner | C partner | validated peptide |
| --- | --- | --- | --- |
| DEK-AFF2 | DEK (P35659) 1–253 | AFF2 (P51816) 347–end | `DKESEEEVS` = DEK 248–253 ∥ AFF2 347–349 |
| MYB-NFIB | MYB (P10242) 1–401 | NFIB (O00712) 416–end | `QFIDSSWYL` = MYB 397–401 ∥ NFIB 416–419 |

Both validated peptides genuinely span their breakpoint, and neither occurs
anywhere in the UniProt human reference proteome, so both pass the tool's own
novelty filter as a fusion candidate should.

One transcription note. The paper's Fig. 2j legend spells the DEK-AFF2
peptide `DEKSEEEVS`, while the main text, the methods and the TCR work all
spell it `DKESEEEVS`. Only `DKESEEEVS` maps to the DEK/AFF2 junction;
`DEKSEEEVS` maps nowhere in either protein. The legend is a typo and
`DKESEEEVS` is used throughout here.

The breakpoint windows are every 8-, 9-, 10- and 11-mer containing at least
one residue from each partner: 34 peptides for DEK-AFF2, 20 for MYB-NFIB.

Arm 3's peptide list is the union of Supplementary Data 8, 9 and 10 of the
lncRNA paper, 118 unique sequences, of which the 114 that are 8–11 residues
long can be scored. HCT116's class-I type is not stated in that paper, but
its own NetMHCpan annotations name the alleles it typed against, and those
are what arm 3 uses: A\*01:01, A\*02:01, B\*18:01, B\*40:01, B\*45:01,
C\*05:01, C\*07:01.

## Two percentiles, and what each one means

**Within the breakpoint window.** The honest ranking for a panel decision.
The denominator is small — 34 and 20 peptides — so the percentile is coarse,
but it is the real candidate space.

**Against a self background.** 60,000 unique 9-mers sampled from the UniProt
human reference proteome (`make_background.py`, seed 20231), scored on the
same alleles in the same run. This gives a fine-grained percentile and says
whether the peptide looks like a plausible ligand at all. It is *not* a decoy
set matched to the candidates' own loci, so a high percentile here is a
weaker claim than a high rank in the window.

All runs are peptide-list runs with no transcript table, so the abundance
term is exactly 1 for every peptide alike and drops out of the ranking. The
runs say so themselves. That is deliberate: the published papers do not give
per-gene TPM for these patients, and inventing one would put a number in the
score that no data supports.

## Arm 1 — MYB-NFIB / `QFIDSSWYL`: a hit

`QFIDSSWYL` comes 2nd of the 20 breakpoint peptides and 1st of the 5 9-mers,
at 1,200 nM on A\*02:01 with a low predicted detectability penalty. Against
60,000 self 9-mers it sits at the 94.0th percentile. Had you ordered the top
few peptides off this ranking you would have ordered the one that worked.

With one wrinkle that matters. The peptide that outranks it, `LQFIDSSWYL`, is
a peptide the paper *tested and found negative*: T2 cells pulsed with the
10-mer did not stimulate a T cell response, nor did the 8-mer `FIDSSWYL`,
which the tool puts 4th. So the tool's top three contains one true positive
and two tested negatives. Binding and length preference are not immunogenicity,
which is the limitation the tool states about itself, and this arm shows what
that costs in practice.

## Arm 2 — DEK-AFF2 / `DKESEEEVS`: a miss

`DKESEEEVS` comes 17th of 34 — the middle of its own candidate space — and at
the 34.0th percentile against self, below the median self 9-mer. MHCflurry
gives it 24,028 nM, best on B\*38:01, and essentially no affinity on the two
alleles that actually presented it. A panel built from the top of this
ranking would have missed it.

Two things are worth separating here. The first is a guess that did not
survive testing. C-locus alleles are the thinnest part of any class-I
predictor's training data, and this peptide was presented on C\*04:01 and
C\*12:03, so weak C coverage looked like the explanation. Scoring the
detectability set under a C-only panel and under an A/B panel gave MS-missed
AUCs of 0.699 and 0.640 — if anything the opposite direction, and both well
below the 0.825 of a panel containing the true restricting allele, so the
comparison is confounded by that rather than by locus. Treat the C-locus
explanation as untested. The second is that this is a hard case for
prediction generally, not a defect peculiar to this tool: the paper's authors
used NetMHCpan 4.0 and then tested *all* fusion peptides "regardless of
predicted HLA binding", which is how they found it at all. A poly-glutamate
acidic 9-mer on HLA-C is close to a worst case.

It stays in this directory because a validation set that only keeps the
successes is not a validation set.

## Arm 3 — HCT116 lncRNA ligands: bulk enrichment

The 114 scorable MS-observed lncRNA peptides sit at a median 94.5th
percentile on `p_bind` and 79.9th on `p_detect` against 20,000 self 9-mers on
the same seven alleles; 71 of the 114 are in the top 15% on `p_bind`. Four of
the five peptides the paper names in its text land in the top 6%; the fifth,
`LSLSLSLQFS` from HELLPAR, sits at the 15.1st percentile on `p_bind` and the
11.7th on `p_detect` — a low-complexity repeat that neither model likes.

Read this arm narrowly. Most random self 9-mers are not HLA binders and these
118 are, so a large part of the separation is binding, which is MHCflurry's
work and not this tool's. A clean test of the detectability model would
compare MS-observed lncRNA peptides against lncRNA peptides from the *same*
ORFs that MS did not recover, and the paper does not publish the ORF set
needed to build that negative. Arm 3 therefore shows that real, recovered
non-canonical ligands come out near the top of the ranking, and no more.

## Files

```
inputs/
  DEK-AFF2_fusion_protein.fa        reconstructed junction protein, breakpoint in the header
  DEK-AFF2_junction_8to11.txt       34 breakpoint-spanning peptides
  DEK-AFF2_junction_9mer.txt        the 8 of those that are 9-mers
  MYB-NFIB_fusion_protein.fa
  MYB-NFIB_junction_8to11.txt       20 breakpoint-spanning peptides
  MYB-NFIB_junction_9mer.txt        the 5 of those that are 9-mers
  hct116_lncrna_observed_8to11.txt  114 MS-observed lncRNA peptides
  background_self_9mer_60k.txt      self background, from make_background.py
  background_self_9mer_20k.txt      its first 20,000 lines, for arm 3
outputs/
  accm9_myb_nfib_junction.tsv       arm 1, ranked
  mskhn1_dek_aff2_junction.tsv      arm 2, ranked
  background_percentiles.tsv        every validated peptide's rank against the background
make_background.py                  samples the self background
reproduce.sh                        re-runs all of it
```

The three background runs are 140,000 peptide-allele batches and write about
12 MB of TSV, so they are not committed. `reproduce.sh` regenerates them.

## Reproducing

```bash
../../setup.sh                               # once: venv + MHCflurry models
export MHCFLURRY_DOWNLOADS_DIR=../../.mhcflurry
python ../../tool/scripts/fetch_proteome.py proteome/human.fasta.gz
./reproduce.sh
```

About 20 minutes on four cores, nearly all of it the background runs.
