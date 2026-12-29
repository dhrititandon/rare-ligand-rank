# Fusion arm: example data and expected output

An end-to-end validation of the fusion class, run blind by an independent
agent. The agent was given the expression matrix, the translation helper, this
repository at a pinned commit and a list of HLA alleles — and no peptide list,
no gene list and no reference to the publication these samples come from. The
ranked tables under `expected_output/` are that run.

The point of recording it this way is that nothing in the pipeline was tuned
toward a known answer. Where the recovered peptides land is a result, not a
target.

| | |
| --- | --- |
| tool commit | `d7d7d78b148f5389a992faa79b705eb891fbcf9d` |
| samples | 8 (`MSK-HN1`, `ACC_M9`, `ACC_P11`, `ACC_M1`, `ACC_P18`, `ACC_P15`, `ACC_P13`, `ACC_P14`) |
| fusion junctions in the matrix | 1,916 |
| alleles | `HLA-A*02:01 A*01:01 A*03:01 A*24:02 B*07:02 C*07:01`, the same six for every sample |
| lengths | 8, 9, 10, 11 |
| selection | `--selection either`, all thresholds at their defaults |

## Files

```
BRIEF.md                 the protocol the agent followed
fusion_blind_pack.zip    exactly what the agent was handed (BRIEF.md, the matrix, the helper)
make_arriba.py           the translation helper — see the warning below
expected_output/         the agent's run
```

`fusion_blind_pack.zip` contains the matrix, so the matrix is not stored twice.
Unpack it to get `inputs/transcript_tpm_with_fusions-2.tsv`
(sha256 `a8969c55bd28839af6558f0606ca5799abb73eeb98bd1b6f09c23ec5bd12df3f`).

## `make_arriba.py` takes a Salmon TPM matrix, not any TPM table

**This helper is not a general-purpose converter.** It reads the specific
matrix described below and nothing else. Handing it an arbitrary TPM table
will fail, or worse, produce plausible output from the wrong rows.

It requires all of:

- a `transcript_id` column whose fusion rows are keyed
  `FUS|GENE1--GENE2|chrA:pos|chrB:pos` — the breakpoints are parsed out of
  that string, so a matrix that names fusions any other way yields nothing;
- a `transcript_type` column, with the value `fusion` marking those rows;
- `fusion_supported`, `supported_in` and `high_confidence` columns, used for
  the confidence label it writes;
- breakpoint coordinates on **GRCh37/hg19**, matching the GENCODE v19
  annotation and hg19 genome passed with `--gtf` and `--genome`.

In other words it expects the output of the specific Salmon quantification
described in the next section. A gene-level matrix, a Salmon matrix without
fusion rows, a matrix from another caller, or the same pipeline run against
GRCh38 will all either produce an empty fusion table or translate the wrong
sequence. It is published here so this validation can be reproduced, not as a
supported entry point.

## How the matrix was made

> Paired-end RNA-seq reads (2×125 bp) for 8 samples (PRJNA527992) were
> streamed from SRA with fastq-dump (sra-tools 3.4.1). Gene fusions were
> discovered de novo from the RNA data alone. Reads were pseudoaligned to
> GENCODE v18 transcripts (primary chromosomes) with kallisto 0.46.2 (quant
> --fusion, k=31), and candidate fusions were called with pizzly 0.37.3
> (--align-score 2; insert size set to the 95th percentile of each sample's
> fragment-length distribution, minimum 400). Gene pairs with ≥2 split reads
> in at least one sample were kept and merged across samples by genomic
> breakpoint, giving 1,969 unique fusion junctions. For each junction, a
> fusion transcript sequence spanning ±300 nt around the breakpoint was built
> and added to the GENCODE v18 transcriptome. All samples were then quantified
> against this combined index with Salmon 1.10.3 (k=31, -l A
> --validateMappings --gcBias --seqBias), so fusion and native transcripts
> were estimated together in a single EM. Per-sample transcript TPMs were
> merged into one matrix. Fusions were annotated as supported when a sample
> had ≥3 high-quality junction-spanning fragments (≥10 nt anchor on each side,
> with the alignment scoring better on the fusion than on any native
> transcript) and ≥1 bridging read pair. A fusion was flagged high-confidence
> when it was also not an adjacent same-strand read-through (<200 kb), not
> between members of the same gene family, and not involving a mitochondrial
> or ribosomal partner.

Two consequences worth keeping in mind when reading the output. Fusion and
native transcripts compete in one EM, so a junction's TPM is an estimate made
against its own partners' native transcripts, not an independent count. And
the 1,969 junctions above become 1,916 rows here, so some were dropped between
quantification and this matrix.

## Expected output

`expected_output/` holds the agent's run in full.

```
agent_run_report.pdf          the agent's own write-up, including its criticisms
validated_peptides.tsv        where the published peptides landed (see below)
fusions_arriba.tsv.gz         the translated fusion table every ranking derives from
translate_report.tsv          per-reason translation counts
ranked/<sample>.ranked_blindspot.tsv.gz    the ranked tables, all 60 columns
top50/<sample>.top50.tsv                   the top 50 of each
selection/<sample>.fusion_selection_stats.tsv.gz   all 1,916 junctions, kept and dropped
logs/<sample>.{log,run_report.txt,selection_report.txt,fusion_report.txt}
```

Generation is identical in every sample, because it precedes selection:
109,978 windows, 32,508 dropped as present in the reference proteome, 74,030
novel. What differs is how many survive selection:

| sample | ranked | junctions represented |
| --- | --- | --- |
| MSK-HN1 | 784 | 13 |
| ACC_M9 | 485 | 10 |
| ACC_P11 | 679 | 16 |
| ACC_M1 | 1,351 | 37 |
| ACC_P18 | 4,741 | 106 |
| ACC_P15 | 471 | 10 |
| ACC_P13 | 434 | 10 |
| ACC_P14 | 337 | 9 |

Every ranked row in every sample took its abundance from the junction's own
matrix row; the partner-gene fallback never fired, because the fusion table
was built from the same matrix.

## Where the published peptides landed

These samples are from Yang *et al.*, *Nature Medicine* 25:767–775 (2019),
"Immunogenic neoantigens derived from gene fusions stimulate T cell
responses" — [PMC6558662](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC6558662/),
[doi:10.1038/s41591-019-0434-2](https://doi.org/10.1038/s41591-019-0434-2).
The agent did not know this.

Full table in `expected_output/validated_peptides.tsv`.

| peptide | sample | rank | of | junction | paper restriction |
| --- | --- | --- | --- | --- | --- |
| `QFIDSSWYL` | ACC_M9 | **1** | 485 | MYB--NFIB `chr6:135517140\|chr9:14088325` | A\*02:01, dextramer-positive |
| `SLASPLQSWYL` | ACC_P11 | **1** | 679 | MYB--NFIB `chr6:135524462\|chr9:14088325` | A\*02:01 |
| `SLASPLQSWYL` | ACC_P14 | **2** | 337 | MYB--NFIB `chr6:135524462\|chr9:14088325` | A\*02:01 |
| `SLASPLQPT` | ACC_P11 | **7** | 679 | MYB--NFIB `chr6:135524462\|chr9:14113080` | A\*02:01 |
| `MMYSPICLTQT` | ACC_P18 | 683 | 4,741 | NFIB--MYB `chr9:14313481\|chr6:135516886` | A\*02:01 |
| `DKESEEEVS` | MSK-HN1 | 423 | 784 | DEK--AFF2 `chr6:18249882\|chrX:147891400` | C\*04:01 / C\*12:03, T-cell reactive |

All six were generated de novo from the matrix, at the correct junctions,
without any peptide input. Four of the six rank in the top 7 of their sample.

The two that rank poorly are worth reading carefully rather than averaging in:

- **`DKESEEEVS`** is restricted to HLA-C\*04:01 or C\*12:03 in the paper, and
  **neither allele was in the panel this run used**. Its best score here is
  against C\*07:01 at 26,574 nM, which is a non-binder. This is a miss caused
  by the allele panel, not by generation or ranking — the peptide was built,
  carried through the novelty filter and ranked; it simply had no allele to
  bind. Re-running MSK-HN1 with its own genotype is the honest test for this
  one, and has not been done here.
- **`MMYSPICLTQT`** sits in the one sample with an order of magnitude more
  candidates than any other (4,741 from 106 junctions), on a junction at 4.7
  TPM. Rank 683 of 4,741 is the 86th percentile.

Note also that `QFIDSSWYL`'s best allele here is A\*24:02, not the A\*02:01
the paper reports; the peptide is recovered either way, but the predicted
restriction disagrees.

## Known problems

The agent's report, `expected_output/agent_run_report.pdf`, is included
unedited and should be read before relying on any of this. Its findings:

**`make_arriba.py` was not deterministic**, and this has been fixed in the
copy in this directory. `load_gtf` iterated a `set`, so the insertion order of
each gene's transcripts followed the process's string hash seed, and `pick_tx`
broke CDS-length ties on whichever transcript came first. Two runs on
identical inputs produced different fused proteins for 29 of the 1,916
junctions, and a different frame call for some of them. The fix sorts the
transcript ids and breaks ties on the id.

Verified: with the fix, two runs under different `PYTHONHASHSEED` values are
byte-identical; with the unfixed helper they are not.

**The recorded expected output predates the fix**, so it is internally
consistent and reproducible from the `fusions_arriba.tsv.gz` stored here, but
it is not what the fixed helper now produces from the matrix. The exact
difference is **19 junctions of 1,916**, listed in
`expected_output/helper_fix_delta.tsv`; three of them change frame
(`CCDC88A--MTIF2`, one of the two `MED23--ITGA6` breakpoints, and
`RBFOX2--RPL41`). The in-frame/out-of-frame totals move from 766/782 to
765/783.

**No junction of MYB, MYBL1, NFIB, DEK or AFF2 is among the 19**, so none of
the six published peptides above is affected. Regenerating the full expected
output under the fixed helper is outstanding work; until then the ranked
tables here should be read as the output of the helper as the agent ran it.

Still open, with the agent's evidence in the report:

- 42 junctions are filed as "out of frame" when the frame is in fact
  *unknown* — the 3' breakpoint is not exonic on the chosen transcript, so the
  offset is undefined. The 782 "out of frame" count is an upper bound.
- 72 junctions have a 5' and 49 a 3' breakpoint that is not exonic on the
  transcript picked, so intronic sequence is joined to the partner. Nothing
  checks that a breakpoint sits at a splice site.
- `translate_report.tsv` gives per-reason counts with no junction ids, so a
  failed junction cannot be traced from the report alone.
- `ranked_blindspot.tsv` leaves `frame` and `biotype` empty on every fusion
  row. Whether a ranked candidate is in-frame or frameshift lives in
  `frame_support` in `candidates_fusion.tsv` and is not carried across.
- The novelty check repeats identically in all eight samples, since it
  precedes selection. Most of the wall-clock time is one computation run eight
  times.
- 265 of the 1,916 junctions are 0.0 TPM in all eight samples and can never be
  selected anywhere.

The command errors the agent hit in the brief (`tool/requirements.txt`,
`mhcflurry-downloads --release`, `selection_stats.tsv`, verifying each
chromosome download) have been corrected in `BRIEF.md`. The copy inside
`fusion_blind_pack.zip` is left exactly as the agent received it.
