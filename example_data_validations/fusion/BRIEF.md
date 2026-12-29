# Fusion-derived HLA class I peptide candidates: run protocol

A self-contained protocol for generating novel class I peptide candidates from
fusion transcripts, using the `rare-ligand-rank` tool. Follow it end to end and
record what comes out. It contains no expected results: do not infer from the
wording of any step what the answer should be.

Everything you need is listed in §1. Do not bring in any other candidate list,
peptide list, gene list or prior expectation about which fusions matter.

---

## 1. Inputs

| file | what it is |
| --- | --- |
| `$PACK/inputs/transcript_tpm_with_fusions-2.tsv` | the abundance matrix: transcript-level TPM for 8 samples, with fusion-junction rows in the same table |
| `$PACK/scripts/make_arriba.py` | a translation helper, described in §4. Not part of the tool |
| `github.com/dhrititandon/rare-ligand-rank`, commit `d7d7d78` | the tool |

## Where these files are

Everything but the public reference files is in this archive:

```
BRIEF.md                                  this file
inputs/transcript_tpm_with_fusions-2.tsv  the abundance matrix
scripts/make_arriba.py                    the translation helper of section 4
```

Where the commands below say `$PACK`, use the directory this archive unpacked
to. The GENCODE annotation, the genome and the proteome are public and the
commands in section 2 fetch them.

Checksums:

```
a8969c55bd28839af6558f0606ca5799abb73eeb98bd1b6f09c23ec5bd12df3f  transcript_tpm_with_fusions-2.tsv
9bcc8846cf2932cef3ba6b3fcc0f5feb324b70a49e300def674c730cfa16e859  make_arriba.py
```

### The matrix

15 columns. Seven are annotation, eight are samples:

```
transcript_id  transcript_type  gene_id  gene_symbol  fusion_supported  supported_in  high_confidence
MSK-HN1  ACC_M9  ACC_P11  ACC_M1  ACC_P18  ACC_P15  ACC_P13  ACC_P14
```

Rows are of two kinds, distinguished by `transcript_type`:

- `gencode_v18` — ordinary annotated transcripts, keyed by Ensembl transcript id.
- `fusion` — fusion junctions, keyed `FUS|GENE1--GENE2|chrA:pos|chrB:pos`, for
  example `FUS|AAA1--BBB2|chr1:1000000|chr7:2000000`. One row per distinct
  breakpoint pair, so one gene pair may hold several rows with different
  coordinates and different abundances. **Treat those as separate entities.**
  Two junctions of one pair can encode entirely different peptides.

`transcript_id` is unique across the whole file. Do not collapse the matrix onto
`gene_symbol`: several junctions share a symbol and you would lose their
per-junction abundance. The tool keys on `transcript_id` by default and will
stop with an error if you force it onto a repeated id.

### Genome build

**The coordinates are GRCh37/hg19, and the matching annotation is GENCODE v19.**
The `gencode_v18` label in `transcript_type` is not the build to use. Using
GRCh38 will translate the wrong sequence at every breakpoint and fail silently —
you will still get peptides, and they will be wrong.

### HLA allotypes

Use this panel, applied **identically to every sample**:

```
HLA-A*02:01 HLA-A*01:01 HLA-A*03:01 HLA-A*24:02 HLA-B*07:02 HLA-C*07:01
```

These are supplied as a common-allele panel, not as sample-matched genotypes.
Run all eight samples against the same six alleles so that nothing about allele
choice distinguishes one sample from another. If runtime is a problem you may
reduce to `HLA-A*02:01` alone, but then do so for all eight samples and say so.

---

## 2. Reference data to fetch

```bash
mkdir -p refs && cd refs

# GENCODE v19 annotation (GRCh37)
curl -L --retry 5 --retry-delay 10 -C - -O \
  https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_19/gencode.v19.annotation.gtf.gz

# hg19 genome, per chromosome (a single whole-genome download is prone to
# resetting mid-transfer; 24 smaller files are more reliable)
for c in $(seq 1 22) X Y; do
  curl -L --retry 5 --retry-delay 10 -C - -O \
    "https://hgdownload.soe.ucsc.edu/goldenPath/hg19/chromosomes/chr${c}.fa.gz"
done
# verify each chromosome before concatenating: a truncated download here
# produces wrong sequence at every breakpoint on that chromosome, silently
for f in chr*.fa.gz; do gzip -t "$f" || echo "TRUNCATED: $f"; done
cat chr{1..22}.fa.gz chrX.fa.gz chrY.fa.gz > hg19.fa.gz

# Human reference proteome, for the novelty filter
curl -L --retry 5 -o uniprot_human.fasta.gz \
  'https://rest.uniprot.org/uniprotkb/stream?query=proteome:UP000005640&format=fasta&compressed=true'
gunzip uniprot_human.fasta.gz
cd ..
```

The proteome is what makes a candidate *novel*: any window already present in it
is dropped. Record how many entries your download has, since the filter's
strictness depends on it.

---

## 3. Set up the tool

```bash
git clone https://github.com/dhrititandon/rare-ligand-rank.git
cd rare-ligand-rank
git checkout d7d7d78b148f5389a992faa79b705eb891fbcf9d
git rev-parse HEAD          # confirm it reads d7d7d78b...
python3 -m venv .venv && source .venv/bin/activate
pip install -r tool/requirements.txt
export MHCFLURRY_DOWNLOADS_DIR="$PWD/.mhcflurry"
# --release is required when MHCFLURRY_DOWNLOADS_DIR is set, as it is above
mhcflurry-downloads fetch models_class1_presentation --release 2.0.0
```

Confirm the tool is sound before using it, and record the three totals:

```bash
python selftest_variants.py
python selftest_novel.py
python tool/scripts/selftest.py
```

All three must pass. If any check fails, stop and report it rather than
working around it.

---

## 4. Translate the fusion rows into the tool's fusion input

The fusion class reads an **already-translated fused protein**. It does not
reconstruct a peptide from breakpoint coordinates, so the matrix's `FUS|` rows
cannot be fed to it directly. `make_arriba.py` does that translation: for each
junction it picks the longest-CDS GENCODE transcript of each partner that spans
the breakpoint, joins the 5' partner's CDS-start-to-breakpoint sequence to the
3' partner's breakpoint-onward sequence, determines frame, and writes an
Arriba-shaped table with a `peptide_sequence` column carrying `|` at the
breakpoint and a lowercase tail where the fusion is out of frame.

```bash
python $PACK/scripts/make_arriba.py \
    --matrix  $PACK/inputs/transcript_tpm_with_fusions-2.tsv \
    --gtf     refs/gencode.v19.annotation.gtf.gz \
    --genome  refs/hg19.fa.gz \
    --out     fusions_arriba.tsv \
    --report  translate_report.tsv
```

Record from `translate_report.tsv`: how many junctions translated, how many were
in frame versus out of frame, and the reasons for those that produced nothing.
A junction that fails here cannot produce candidates downstream, so this
report bounds everything that follows.

This script is **not** part of the tool and has not been reviewed as part of it.
Read it before trusting its output. If you disagree with how it picks a
transcript or calls frame, say so — that is a finding worth having.

---

## 5. Generate and rank candidates

One run per sample. Each sample is the test group in turn, with the other seven
as the reference — so no sample is ever compared against itself.

```bash
ALL="MSK-HN1 ACC_M9 ACC_P11 ACC_M1 ACC_P18 ACC_P15 ACC_P13 ACC_P14"
ALLELES="HLA-A*02:01,HLA-A*01:01,HLA-A*03:01,HLA-A*24:02,HLA-B*07:02,HLA-C*07:01"

for S in $ALL; do
  REF=$(echo $ALL | tr ' ' '\n' | grep -v "^$S$" | paste -sd,)
  python run_pipeline.py --fusion \
      --fusions        fusions_arriba.tsv \
      --fusion-format  arriba \
      --lengths        8,9,10,11 \
      --matrix         $PACK/inputs/transcript_tpm_with_fusions-2.tsv \
      --group          "REF=$REF" \
      --group          "TEST=$S" \
      --test TEST --reference REF --selection either \
      --reference-gtf  refs/gencode.v19.annotation.gtf.gz \
      --proteome       refs/uniprot_human.fasta \
      --alleles        "$ALLELES" \
      --sample-id      "$S" \
      --out-dir        "out/$S" \
      2>&1 | tee "out/$S.log"
done
```

### Why these flags

- `--lengths 8,9,10,11` — class I ligands are predominantly 8-11mers. The
  tool's default is `9` alone, which cannot emit anything of another length.
  Setting this explicitly is the difference between searching the length range
  and searching one slice of it.
- `--selection either` — the union of two rules: *differential* (the test group
  exceeds the reference mean by `--min-log2fc`, default 1.0, and reaches
  `--min-tpm`, default 1.0) and *unique* (on in test, at or below
  `--max-off-tpm`, default 0.5, in every reference sample). The output's
  `selection` column records which rule each row met. Thresholds are left at
  their defaults throughout; do not tune them.
- `--group`/`--test`/`--reference` take column headers verbatim. Columns in no
  group are ignored.
- Abundance for a fusion comes from the junction's own matrix row. The tool
  falls back to the higher TPM of the two partner genes only when the table has
  no row for that junction. Check the `rl_tpm` and `rl_gene` columns to see
  which was used for each row; a partner-gene value can exceed a junction's own
  by orders of magnitude, so a row weighted on the fallback is not comparable to
  one weighted on its own junction.

---

## 6. What to report

For each sample, from `out/<sample>/`:

1. Candidate counts at each stage, as the log reports them: windows generated,
   dropped as present in the reference proteome, surviving as novel, and
   finally ranked.
2. The abundance-provenance line: how many ranked rows took their abundance
   from the junction's own row, how many from the partner fallback, and how
   many had none.
3. The ranked table itself — `ranked_blindspot.tsv` — with at minimum
   `rank, peptide, gene, junction, hla_allele, rl_affinity_nM, rl_p_bind,
   rl_presentation_score, rl_p_detect, rl_tpm, rl_expression_weight,
   score_blindspot`.
4. The top 50 rows, and whether the same fusions recur across samples.

Then, across all eight:

5. Which fusion junctions were **selected** in each sample and which were
   dropped at the selection step, with their `mean_TEST`, `mean_REF` and
   `log2fc` from `selection_stats.tsv`, which the run writes by itself
   (`run_pipeline.py` has no `--stats` flag). A junction can be abundant in a sample
   and still be dropped here; say when that happens and why.
6. Anything the protocol made you do that you think is wrong, any step where
   the tool's behaviour surprised you, and anything in the inputs that does not
   match what this document says about them.

Report the numbers you get. Do not round toward anything, do not leave out a
sample that looks uninteresting, and do not reconcile your output against any
external list.

---

## 7. Known limits of this protocol

Stated so you can judge the output, not so you can correct for them:

- One row per breakpoint pair means a junction's abundance is whatever the
  quantifier assigned to that breakpoint. How the matrix was built is
  described in the repository's `example_data_validations/fusion/README.md`;
  in short, fusions were called with kallisto/pizzly and then quantified
  alongside native transcripts by Salmon in a single EM. Treat the TPM values
  as given, and say if they look internally inconsistent.
- The reference group is the other seven samples, which is a weak control for
  anything shared across the cohort: a junction present in most samples is in
  the reference by construction and can be filtered out as background however
  abundant it is. The selection step's output is where to look for this.
- A frameshift fusion is tiled to its new stop codon, so its peptide count
  depends on where that stop falls. In-frame and frameshift candidates from the
  same junction are not equivalent evidence.
- `make_arriba.py` picks one transcript per partner. A gene with several coding
  isoforms could in principle give a different fused protein from the isoform
  it did not pick.
