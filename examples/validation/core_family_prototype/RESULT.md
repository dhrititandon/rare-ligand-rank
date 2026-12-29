# Core-family grouping: prototype and what it found

Proposed after validation arm 1, where three of the top four peptides in the
MYB-NFIB panel were the same core at different lengths. The worry was that a
shortlist of N peptides is really a shortlist of far fewer hypotheses, and that
grouping candidates by shared core would make a panel cover more distinct loci
for the same synthesis budget.

**The prototype works. The problem it was built for turns out to be small on
tiled runs and large only on junction panels.** Reported here rather than
quietly dropped, because the measurement is the useful part.

## The grouping

Two peptides are in the same family when they share a contiguous window of
`--min-overlap` residues, default 8, the shortest class-I ligand. Two rules:

- `--link leader` (default) walks the ranking top-down. Each peptide joins the
  first head it overlaps, or becomes a head. A family is a **window**: a core.
- `--link components` takes connected components of the same relation. Chains
  join, so on input tiled at step 1 a whole protein becomes one family —
  adjacent 9-mers share 8 residues, so every window links to the next. That is
  a count of **loci**, not of cores.

The first version of this only had the components rule, and on the 67,590-peptide
tiled run below it returned 91 families for 99 source genes, with the largest
holding 3,525 peptides. It was counting genes. That is why the leader rule is
the default: without it the chaining answers a different question than the one
asked.

Nothing here changes the score. `core_family`, `family_size` and `family_rank`
are annotations on the tool's own output.

## What it found

**On a realistic tiled run, almost nothing.** 99 melanoma genes tiled at length
9 into 67,590 candidates, scored on HLA-A\*02:01:

| shortlist | distinct cores | slots on a repeat core |
| --- | --- | --- |
| top 20 | 20 | 0 |
| top 50 | 50 | 0 |
| top 100 | 99 | 1 |
| top 200 | 190 | 10 |

About 5% of a 200-peptide panel, and nothing at all in the top 50. Loosening
the threshold does not change it: at overlap 7 the top 200 holds 188 cores, at
overlap 6 it holds 185. The mechanism is straightforward in hindsight —
shifting a 9-mer by one residue moves the anchor positions, the affinity
collapses, and the neighbour never reaches the top of the ranking. Overall the
run averages 2.30 peptides per family across 29,346 families, but those
families are spread down the list, not stacked at the top.

**On a junction panel, a great deal.** There the whole candidate set is one or
a few loci by construction:

| panel | peptides | cores (leader, overlap 8) | family sizes |
| --- | --- | --- | --- |
| MYB-NFIB, ACC_M9 | 20 | 3 | 15, 4, 1 |
| DEK-AFF2, MSK-HN1 | 34 | 5 | 14, 9, 7, 3, 1 |

So "20 candidates" for MYB-NFIB is 3 hypotheses, and 15 of the 20 are the same
core. That is worth saying on a fusion run, but it is a **warning**, not a
dedupe: a fusion breakpoint genuinely has only one or a few cores, and
collapsing the panel to 3 rows would not give you a better panel, only a
shorter one.

## Why `--one-per-family` is the wrong default, on this evidence

Collapsing a family to its best-scoring member assumes the ranking picks the
right length variant. Validation arm 1 is a direct counterexample: the head of
the big MYB-NFIB family is `LQFIDSSWYL`, which the paper tested and found
negative, and the peptide that actually worked, `QFIDSSWYL`, is second in the
same family. `--one-per-family` on that panel would have dropped the true
positive and kept a tested negative.

Grouping tells you how many distinct cores a panel covers. It does not improve
the choice within a core, and arm 1 says the choice within a core is where this
tool is currently weakest. Where a family matters, ordering the whole family is
probably the right move.

## Suggested use, if any of this is kept

Not as a filter. As two lines in `run_report.txt`: how many distinct cores the
panel covers, and the largest family. On a fusion run that immediately tells
someone their 34 peptides are 5 hypotheses. On a tiled run it will say 190 of
200, which is also worth knowing, because it means the ranking is not wasting
the panel and no one needs to think about it further.

## Files

```
core_families.py        the grouping
myb_nfib_annotated.tsv  arm 1's panel, annotated
dek_aff2_annotated.tsv  arm 2's panel, annotated
tiled_skcm_100genes.tsv the 67,590-peptide tiled run (not committed, ~9 MB)
tiled_annotated.tsv     the same, annotated (not committed)
```

```bash
python core_families.py ../outputs/accm9_myb_nfib_junction.tsv --out /tmp/x.tsv
```

The tiled run is reproduced with:

```bash
cd ../../../tool
python -m rareligand.cli --alleles "HLA-A*02:01" \
  --transcripts <a gene_symbol/tpm table> \
  --proteome <human.fasta.gz> --top-genes 100 --lengths 9 \
  --out tiled_skcm_100genes.tsv
```
