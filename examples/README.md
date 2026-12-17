# Example inputs

A miniature dataset that the whole pipeline runs on in seconds. Every file
here was built by `make_examples.py`, which lays out one 7 kb chromosome and
then writes the annotation, the assembly, the abundances and the variants
against it, so the files agree with each other base for base and the answers
are known rather than guessed.

Use it to see the outputs, to check an install, and as the template for the
format of your own files.

## The miniature genome, chrEX

| feature | coordinates | what it is for |
| --- | --- | --- |
| `DEMO1` | + strand, CDS at 1001-1150, 1501-1650, 2001-2150 | an ordinary coding gene on the forward strand |
| `DEMO2` | − strand, CDS at 2601-2750, 3001-3150 | the same on the reverse strand, so strand handling is exercised |
| `LINC00EX` | 4001-4150, 4301-4450 | a lincRNA: in the annotation, no protein, so only the non-coding class reaches it. Its ORF carries one 9mer planted from frame +3 of DEMO1's coding transcript, so that excluding lincRNA from the six-frame haystack can be shown not to switch the check off: that one peptide is still dropped, the other 136 survive |
| `MSTRG.1` | 5601-5900 | a transcript overlapping no reference gene, and more than `--intergenic-pad` from the nearest one: the intergenic class |

## The files

| file | what it is | what it should produce |
| --- | --- | --- |
| `genome.fa` | chrEX, 7 kb | — |
| `reference.gtf` | the annotation: exons, CDS and biotypes | — |
| `assembled.gtf` | what StringTie would give you: DEMO1 with exon 2 skipped, DEMO2 unchanged, and MSTRG.1 | the novel junction (1150, 2001), and the intergenic ORF |
| `proteome.fa` | the two reference proteins, UniProt style with `GN=` | the negative control for the novelty check |
| `reference_transcripts.fa` | the reference transcripts, for the six-frame check | — |
| `tpm.tsv` | one abundance per gene | the abundance weight |
| `counts_matrix.tsv` | four samples in two groups | `--matrix --group WT=WT_1,WT_2 --group Mut=Mut_1,Mut_2`: DEMO2 and MSTRG.1 are unique to Mut, LINC00EX is differential |
| `variants.vcf` | five variants, one of each interesting kind | see below |
| `fusions.tsv` | one Arriba-style in-frame call, DEMO1--DEMO2 | the eight 9mers that straddle the join |

## What each example variant is for

| position | change | what the tool should do with it |
| --- | --- | --- |
| chrEX:1501 | missense in DEMO1 | emit the nine 9mers that touch the changed residue |
| chrEX:1036 | synonymous in DEMO1 | emit nothing: every window of it is in the reference proteome, so the novelty check drops all nine |
| chrEX:3114 | one-base deletion in DEMO2, on the minus strand | frameshift: emit every window from the deletion to the new stop. The residues before it still match the reference protein, which is the check that the strand was handled right |
| chrEX:1300 | intronic | skip it, and say so in the counts: no CDS contains it |
| chrEX:2050 | FILTER is `weak_evidence` | skip it unless you pass `--keep-filtered` |

The VCF is a plain VCF 4.2 with one sample column, `TUMOR_1`, a `GT` and an
`AF` field, which is what Mutect2, Strelka and friends produce. Nothing else
in it is read: the tool needs CHROM, POS, REF, ALT, FILTER and, for a
multi-sample file, the genotype of the sample you name with `--sample`.

## Running it

```bash
python run_pipeline.py \
    --gtf             examples/assembled.gtf \
    --reference-gtf   examples/reference.gtf \
    --genome          examples/genome.fa \
    --proteome        examples/proteome.fa \
    --tpm             examples/tpm.tsv \
    --vcf             examples/variants.vcf \
    --fusions         examples/fusions.tsv \
    --sixframe-fasta  examples/reference_transcripts.fa \
    --alleles         "HLA-A*02:01" \
    --out-dir         example_run
```

Add `--lincrna --noncoding-genes examples/tpm.tsv` for the non-coding class,
which also leaves lincRNA transcripts out of the six-frame haystack,
or `--ref-only` for the annotated baseline. `python selftest_variants.py`
checks the answers in the tables above automatically.

The proteins and intergenic ORFs here are random sequence, so the scores mean
nothing. Only the counts and the bookkeeping are meaningful.
