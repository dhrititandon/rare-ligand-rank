# rare-ligand-rank

Turn an assembled transcriptome, or a repeat/TE annotation, into a ranked
shortlist of **novel** HLA class-I peptide candidates: sequence the reference
proteome does not contain anywhere. The point is to decide which candidates are
worth taking into the lab — which to order for tetramer or multimer staining,
and which to chase by targeted mass spectrometry.

You supply a GTF, plus a per-sample VCF or a fusion call set if you are also
quantifying mutations or fusions. Every candidate is cross-referenced against
the reference proteome and against a six-frame translation of the reference
transcripts before it is scored, so a peptide that survives is not merely
unannotated: it is absent from every frame of the reference transcriptome.

Candidates are scored on HLA binding, antigen generation, transcript abundance
and predicted mass-spec detectability, each in its own column. Every run writes
two rankings: one that penalises predicted detectability, for candidates mass
spectrometry would miss, and one that ignores it.

**It does not predict immunogenicity.** Nothing here says whether a T cell will
respond, and no column should be read that way.

## The five candidate classes

Each is a different way of being absent from the reference.

| class | flag | where it comes from | needs |
| --- | --- | --- | --- |
| `novel_junction` | `--novel-junctions` | a splice junction in your GTF that the annotation does not have | your GTF (**on by default**) |
| `unannotated` | `--unannotated` | an ORF in a transcript that overlaps no reference **exon**: intergenic loci, loci inside introns, and retained introns | your GTF (**on by default**) |
| `noncoding_orf` | `--lincrna` | an ORF in a transcript the reference GTF labels lincRNA or lncRNA. It is annotated, so no other class reaches it, and it carries no annotated protein | nothing extra |
| `novel_variant` | `--novel-variant` | a peptide spanning a somatic variant: substitution, in-frame indel, or the whole novel tail a frameshift creates | `--vcf` |
| `fusion` | `--fusions FILE` | a peptide spanning a gene fusion (Arriba or STAR-Fusion). A GTF carries one chromosome per transcript, so an interchromosomal fusion cannot be written in one; a same-strand readthrough between neighbours shows up in `novel_junction` already | `--fusions` |

`--fusions FILE` supplies the calls and turns the class on. To get fusions and
nothing else, add the bare `--fusion` flag as well, since passing a file alone
leaves the two defaults in place.

Pass no class flag and you get `novel_junction` and `unannotated`, plus
`novel_variant` if you gave `--vcf` and `fusion` if you gave `--fusions`. Pass
any class flag and you get exactly those.

Two extras: `--noncoding` is `--lincrna` widened to antisense, retained intron,
processed transcript and the pseudogenes; `--ref-only` is the opposite of all of
them, tiling the reference proteome for the expressed genes as a baseline of
ordinary self peptides.

## What happens to your data

```
  your GTF          reference GTF        genome FA        VCF / fusions
      │                   │                  │             (optional)
      └─────────┬─────────┘                  │                  │
                ▼                            │                  │
      ┌──────────────────────┐               │                  │
      │ 1. GENERATE          │◀──────────────┴──────────────────┘
      │    novel junctions   │
      │    unannotated ORFs  │   TPM table (--tpm), or a multi-sample TPM
      │    lincRNA ORFs      │   table selected by group (--matrix)
      │    variant peptides  │
      │    fusion peptides   │
      └──────────┬───────────┘
                 │  peptides, with transcript, frame and flanks
                 ▼
      ┌──────────────────────┐
      │ 2. NOVELTY CHECK     │   a) reference proteome: drop any peptide in it
      │                      │   b) six-frame translation of the reference
      │                      │      transcripts: drop junction/unannotated
      │                      │      hits; record variant/fusion hits in
      │                      │      in_reference_sixframe
      └──────────┬───────────┘
                 │  only sequence absent from the reference
                 ▼
      ┌──────────────────────┐
      │ 3. GENERATION TERMS  │   proteasomal cleavage (ProteaSMM, NetCleave),
      │                      │   signal-peptide origin, ERAP1 trimming
      └──────────┬───────────┘
                 ▼
      ┌──────────────────────┐
      │ 4. SCORE             │   MHCflurry presentation + abundance weight
      │                      │   + the detectability model (logistic + CNN)
      └──────────┬───────────┘
                 ▼
      ┌──────────────────────┐
      │ 5. RANK, TWICE       │   score_blindspot = term × (1 − p_detect) × w
      │                      │   score_presence  = term × w
      └──────────┬───────────┘
                 ▼
       ranked_*.tsv, top50_*_<class>.tsv, run_report.txt, MANIFEST.txt
```

## Install

### System prerequisites

| | |
| --- | --- |
| OS | Linux or macOS. Not tested on Windows; WSL works. |
| Python | 3.9 or newer, with `venv`. On a cluster, `module load python/3.11` or similar first. |
| Compilers | none. Everything installs from wheels. |
| Network | needed **once**, for pip and a ~200 MB MHCflurry model download. MHCflurry 2.1 and later pull PyTorch, a ~2.6 GB wheel, so budget 20–30 minutes on an ordinary connection, most of it that one download. On a cluster run `setup.sh` on a login node, not inside a batch job. |
| Disk | about 6 GB for the virtual environment and 200 MB for the models, both inside the clone. |
| Memory | 4 GB for the example data; 32–48 GB for a human run with `--build-sixframe` or a TE annotation. |
| Optional | NetCleave (your own checkout, `--netcleave-repo`) and SignalP 6.0 (`--signalp`). Neither is bundled. Without NetCleave that column is blank; without SignalP the bundled signal-peptide model is used. |

### Setup

```bash
git clone git@github.com:dhrititandon/rare-ligand-rank.git
cd rare-ligand-rank
bash setup.sh
```

`setup.sh` creates `.venv/`, installs MHCflurry, numpy and pandas, downloads the
MHCflurry 2.0 models and runs all three self-test suites. It takes 10–20
minutes, most of it pip resolving TensorFlow. All three suites must pass before
a real run:

```bash
python selftest_novel.py          # 54 checks, junction and ORF generation
python selftest_variants.py       # 76 checks, variants, fusions, novelty check
python tool/scripts/selftest.py   # 28 checks, the scoring model
```

Then, in every shell that runs the pipeline:

```bash
source .venv/bin/activate
export MHCFLURRY_DOWNLOADS_DIR=$PWD/.mhcflurry
```

## Command examples

All of them assume the activated venv. Run the pipeline once per sample:
alleles, variants and abundances are per-sample.

### Start on the example dataset

`examples/` holds a miniature genome, annotation, assembly, abundance table,
VCF and fusion call that are consistent with each other by construction. The
whole pipeline runs on them in seconds, so you can see the outputs before
pointing it at real data.

```bash
python run_pipeline.py \
    --gtf             examples/assembled.gtf \
    --reference-gtf   examples/reference.gtf \
    --genome          examples/genome.fa \
    --proteome        examples/proteome.fa \
    --tpm             examples/tpm.tsv \
    --sixframe-fasta  examples/reference_transcripts.fa \
    --six-frame \
    --alleles         "HLA-A*02:01" \
    --out-dir         example_run
```

See [examples/README.md](examples/README.md) for what each file is and which
answer it is meant to produce.

### 1. Novel splice junctions

```bash
python run_pipeline.py \
    --novel-junctions \
    --gtf             assembled.gtf \
    --reference-gtf   gencode.v50.annotation.gtf.gz \
    --genome          GRCh38.primary_assembly.genome.fa.gz \
    --proteome        UP000005640_9606.fasta.gz \
    --tpm             tpm.tsv \
    --known-junctions normals_junctions.tsv \
    --alleles         "HLA-A*02:01,HLA-B*07:02" \
    --sample-id       Treatment_1 \
    --build-sixframe --six-frame \
    --out-dir         run_junctions
```

`--known-junctions` subtracts junctions seen in normal tissue. Without it the
class is novel versus the annotation, not tumour-specific. Add
`--in-frame-only` to drop frameshift junctions.

### 2. Unannotated transcription (including TE-derived)

```bash
python run_pipeline.py \
    --unannotated \
    --unannotated-vs  exon \
    --unannotated-pad 0 \
    --min-orf-aa      30 \
    --gtf             GRCh38_GENCODE_rmsk_TE.gtf \
    --reference-gtf   gencode.v50.annotation.gtf.gz \
    --genome          GRCh38.p14.genome.fa \
    --proteome        UP000005640_9606.fasta.gz \
    --tpm             te_tpm.tsv \
    --alleles         "HLA-A*02:01,HLA-B*44:03" \
    --sample-id       Treatment_1 \
    --build-sixframe --six-frame \
    --max-candidates  500000 \
    --out-dir         run_unannotated
```

`--unannotated-vs exon` with `--unannotated-pad 0` is the definition you want
for repeats and TEs: anything transcribed from somewhere the annotation does not
call exonic (intronic copies included). `--unannotated-vs gene` excludes
everything intronic.

For a TE count matrix, convert to TPM first, because repeat features differ in
length by orders of magnitude:

```bash
python counts_to_tpm.py --counts te_counts.tsv \
    --gtf GRCh38_GENCODE_rmsk_TE.gtf --feature exon --out te_tpm.tsv
```

### 3. lincRNA ORFs

```bash
python run_pipeline.py \
    --lincrna \
    --gtf             assembled.gtf \
    --reference-gtf   gencode.v50.annotation.gtf.gz \
    --genome          GRCh38.primary_assembly.genome.fa.gz \
    --proteome        UP000005640_9606.fasta.gz \
    --tpm             tpm.tsv \
    --noncoding-genes tpm.tsv \
    --alleles         "HLA-A*02:01" \
    --sample-id       Treatment_1 \
    --build-sixframe --six-frame-coding \
    --out-dir         run_lincrna
```

The flag also decides which FASTA `--build-sixframe` writes:
`reference_cds.fa.gz` in coding mode, `reference_transcripts.fa.gz` under
`--six-frame`. The two are different search sets under different names, so a
FASTA built for one run can be reused by another only if both used the same
flag; point a coding run at a whole-transcript FASTA and the check silently
answers a wider question.

`--tpm` is your ordinary expression table, not a lincRNA-only one. The class
tiles only the lincRNA genes that appear in it, because tiling every lincRNA in
GENCODE is tens of millions of peptides; `--noncoding-genes` takes a different
list if you want one. One of `--six-frame` and `--six-frame-coding` is
**required** on any run that does a six-frame check, so that which search set
a run used is on the command rather than inferred from the other flags; a run
with neither `--sixframe-fasta` nor `--build-sixframe` does no such check and
does not want either flag. `--six-frame-coding` is the one a non-coding run
wants: the search set is the CDS of the protein-coding
transcripts and nothing else, so a lincRNA ORF peptide is dropped when that
sequence is in a coding transcript and kept when the only copy is another
pseudogene or retained intron. Pass `--six-frame` for the other option, every
annotated transcript in the reference, where a hit on a non-coding candidate
is recorded in `in_reference_sixframe` rather than dropping the row, because
the candidate's own source transcript is in the set and the search can only
say yes.

### 4. Somatic variants

```bash
python run_pipeline.py \
    --novel-variant \
    --vcf             sample.vcf \
    --sample          TUMOR_1 \
    --reference-gtf   gencode.v50.annotation.gtf.gz \
    --genome          GRCh38.primary_assembly.genome.fa.gz \
    --proteome        UP000005640_9606.fasta.gz \
    --tpm             tpm.tsv \
    --alleles         "HLA-A*02:01" \
    --sample-id       Treatment_1 \
    --build-sixframe --six-frame \
    --out-dir         run_variants
```

The reference CDS is rebuilt from `--genome`, the ALT allele substituted, and
every peptide touching the change emitted. The REF allele is checked against the
genome, so your VCF and your reference genome build must match: where they do
not, the variant is skipped and counted rather than mistranslated, and a VCF
from the wrong build produces nothing. Synonymous changes drop out by
themselves at the proteome check.

### 5. Gene fusions

```bash
python run_pipeline.py \
    --fusion \
    --fusions         fusions.tsv \
    --fusion-format   auto \
    --min-fusion-confidence high \
    --reference-gtf   gencode.v50.annotation.gtf.gz \
    --genome          GRCh38.primary_assembly.genome.fa.gz \
    --proteome        UP000005640_9606.fasta.gz \
    --tpm             tpm.tsv \
    --alleles         "HLA-A*02:01" \
    --sample-id       Treatment_1 \
    --build-sixframe --six-frame \
    --out-dir         run_fusions
```

Arriba's `fusions.tsv` or STAR-Fusion's coding-effect table, decided from the
header. Only windows straddling the join are emitted; a frameshift fusion is
tiled to the new stop.

**Abundance for a fusion** comes from the junction's own row in `--tpm` or
`--matrix` when there is one. A junction is looked up as
`GENE1--GENE2|breakpoint1|breakpoint2`, which is the `orf_id` on every fusion
candidate; a quantifier that tags its rows, as `FUS|GENE1--GENE2|bp1|bp2`, is
matched too. Quantify the junctions and each one weights its own peptides,
which matters because two junctions of one gene pair encode different peptides
and often differ in abundance by orders of magnitude.

Only when the table has no row for the junction does the fallback apply: the
higher TPM of the two partner genes, on the grounds that the transcript exists
if either promoter is firing. That is an argument about presence and not about
quantity — a fusion at 5 TPM beside a partner at 7,000 is not a transcript at
7,000 — so prefer a junction-level table where you have one, and check
`rl_tpm` to see which was used.

### 6. Annotated baseline

```bash
python run_pipeline.py \
    --ref-only --top-genes 200 \
    --proteome UP000005640_9606.fasta.gz \
    --tpm tpm.tsv --alleles "HLA-A*02:01" --out-dir run_baseline
```

Ordinary self peptides from the most abundant genes, to compare the novel
rankings against.

### 7. Treatment versus control

With several samples in two groups instead of one abundance column, replace
`--tpm` with `--matrix`: a TSV of TPM for several samples, one row per gene or
transcript and one column per sample, with the sample names in the header. The
pipeline selects transcripts by group before any peptide is made.

```bash
python run_pipeline.py \
    --matrix            tpm_multisample.tsv \
    --group             Control=Control_1,Control_2,Control_3 \
    --group             Treatment=Treatment_1,Treatment_2,Treatment_3 \
    --test              Treatment \
    --reference         Control \
    --selection         unique \
    --min-group-samples 2 \
    --highlight-on      Treatment_1 \
    --highlight-any     Treatment_2,Treatment_3 \
    --unannotated --unannotated-vs exon --unannotated-pad 0 \
    --gtf             assembled.gtf \
    --reference-gtf   gencode.v50.annotation.gtf.gz \
    --genome          GRCh38.primary_assembly.genome.fa.gz \
    --proteome        UP000005640_9606.fasta.gz \
    --alleles         "HLA-A*02:01,HLA-B*44:03" \
    --sample-id       Treatment_1 \
    --build-sixframe --six-frame \
    --out-dir         run_treatment_vs_control
```

`--selection unique` keeps transcripts on in `--test` and off in `--reference`;
`differential` keeps those higher in `--test` by `--min-log2fc`; `either` is the
union. `--highlight-on` and `--highlight-any` mark a subset — here, transcripts
on in Treatment_1 and in at least one other treatment sample — useful for
mutant and knockout genomic contexts. The mark does not filter: it arrives as
a `highlight` column on every candidate row.

#### Which column identifies a row

`--id-column` names the column of `--matrix` that identifies a row. By default
it is the first of `transcript_id`, `transcript`, `target_id`, `gene_symbol`,
`gene`, `gene_name`, `symbol`, `gene_id`, `name`, `id`, `feature` that the
matrix has, so a transcript-level table is keyed on the transcript and a
gene-level one on the gene.

This matters because a transcript-level matrix usually carries a gene column
too. Keying it on the gene lands every transcript of a gene on one key and
discards all but one row, and quantified fusion junctions are the worst case:
many junctions of one gene pair share a symbol, so a whole junction set
becomes a single row.

If the chosen column has repeated values the run **stops** and names the
alternatives with their repeat counts, rather than overwrite rows silently.
Pass `--id-column` to resolve it — including the repeating column itself, if
collapsing is genuinely what you want, in which case the last row of each
repeated id wins and every collapse is logged. A gene-level table with two
genes sharing a symbol is a real case of this.

The selected abundance table (`selected_abundance.tsv`) names its first
column after whichever column was keyed on, and the rest of the pipeline
follows that, so a transcript-keyed run stays transcript-keyed throughout.

## Output columns

Everything lands in `--out-dir`. The tables you probably want are
`top50_blindspot.tsv` (overall), `top50_blindspot_<class>.tsv` (one per class
present), the `top50_presence_*` equivalents without the MS penalty, and
`run_report.txt` for what was dropped and why. `*_noseqnet.tsv` copies are the
logistic model alone, without the CNN.

`dropped_candidates.tsv` is the other half of the story: one row for every
candidate that was built and then discarded, with `drop_reason` (in the
reference proteome, in a six-frame translation, or no selected transcript or
gene) and `drop_matched`, the reference protein or the transcript and frame
the peptide was found in. Without it a count in a report is all that survives
a drop, and a peptide that was tiled and then filtered cannot be told from
one the tool never built — which is the difference between "the tool missed
this ligand" and "the tool rejected it, here is what it matched".

### Output column headers

| column | meaning |
| --- | --- |
| `rank` | position in this table, 1 = top |
| `sample_id` | the `--sample-id` label for this run |
| `peptide` | the candidate peptide |
| `hla_allele` | the allele this row was scored for; a peptide appears once per allele |
| `gene` | gene symbol the peptide came from |
| `origin` | which candidate class: `novel_junction`, `unannotated`, `noncoding_orf`, `novel_variant`, `fusion`, `annotated` |
| `transcript` | the transcript ID the peptide came from |
| `chrom` | chromosome |
| `junction` | the junction's coordinates, for the junction class |
| `strand` | `+` or `-` |
| `frame` | reading frame the peptide was translated in |
| `frame_support` | how the frame is justified: `reference_cds` (agrees with the annotated CDS), `alt_frame` (a different frame of a coding transcript), `de_novo_orf` (an ORF found from scratch) |
| `biotype` | transcript biotype from the reference GTF |
| `n_flank`, `c_flank` | the flanking residues either side, for the cleavage models. Blank when only one side is known |
| `junction_offset_in_peptide` | how many residues into the peptide the junction falls |
| `orf_id` | identifier of the de novo ORF, matching `novel_orfs.faa` |
| `in_reference_sixframe` | 1 if the peptide also occurs in a six-frame translation of the reference. For variants and fusions this is recorded rather than dropped, because a frameshift tail is an alternative frame of the reference by construction; under `--six-frame` the same holds for non-coding ORFs, whose own source transcript is in the search set |
| `peptide_start` | position of the peptide within its source protein or ORF |
| `peptide_occurrences` | how many times the peptide occurs in that source |

### Abundance and group selection

| column | meaning |
| --- | --- |
| `tpm` | transcript abundance used for the weight |
| `tpm_source` | which join gave it: `transcript` (the row's own transcript is in the table), `gene` (the table is gene-keyed), or `sibling_isoform` (the row's transcript has no row of its own, so it took the highest value its gene has). Empty means no abundance at all, which the scorer reads as the maximum weight |
| `group` | which `--group` the row's transcript was selected for |
| `selection` | why it was selected: `unique` or `differential` |
| `log2fc` | log2(test mean / reference mean), with `--pseudocount` added to both |
| `highlight` | 1 if the transcript satisfied `--highlight-on` and `--highlight-any` |
| `selection_key` | the identifier in the selection table this row was matched on. Usually the row's own transcript; when it is a different isoform of the same gene, the row was kept on that sibling's selection because the non-coding class tiles every isoform of a selected gene |

The last four appear only in matrix mode.

### HLA binding and presentation

| column | meaning |
| --- | --- |
| `rl_best_allele` | the allele giving the strongest prediction for this peptide |
| `rl_affinity_nM` | MHCflurry predicted binding affinity, lower is tighter |
| `rl_affinity_percentile` | that affinity's rank among random peptides for the allele, lower is better |
| `rl_p_bind` | affinity mapped to a 0–1 probability of binding |
| `rl_processing_score` | MHCflurry's antigen-processing score, C-terminal cleavage from the flanks |
| `rl_presentation_score` | MHCflurry's presentation score: binding and processing combined. The default `--binding-term` |

### Antigen generation

| column | meaning |
| --- | --- |
| `proc_netcleave` | NetCleave C-terminal cleavage score, blank without `--netcleave-repo` |
| `proc_netchop_cterm`, `proc_netchop_20s` | NetChop 3.1 scores: the MHC-ligand-trained C-terminal network and the 20S in-vitro constitutive digest network. Blank when NetChop is not available |
| `proteasmm_const`, `proteasmm_immuno` | ProteaSMM digest scores for the constitutive and immunoproteasome |
| `proteasmm_immuno_minus_const`, `proc_immuno_minus_const` | the difference: positive means the immunoproteasome favours this cut |
| `erap1_activity_used` | the ERAP1 activity assumed, from `--erap1` or the population average |
| `erap1_trim` | predicted N-terminal trimming of this peptide |
| `erap1_cterm_substrate` | how good an ERAP1 substrate the N-extended precursor is, from its C-terminal residue: 1.0 hydrophobic, 0.5 other, 0.0 charged. Reported separately from `erap1_trim` so it informs a reading without reordering the panel |
| `signal_peptide` | 1 if the peptide lies inside a predicted or annotated signal peptide |
| `signal_peptide_source` | where that call came from: UniProt, SignalP, or the bundled model |
| `has_transmembrane` | 1 if the source protein has a transmembrane segment |
| `sp_region_origin` | where the peptide sits relative to the signal peptide: `signal`, `mature`, or `unknown` when the protein has no annotation |
| `secretory_route` | 1 when `sp_region_origin` is `signal`, i.e. the peptide itself comes from inside the signal peptide |
| `cterm_constraint_applies` | 0 only for signal-peptide-derived rows, where the C-terminal cleavage constraint is lifted; 1 otherwise |

### Detectability and the final scores

| column | meaning |
| --- | --- |
| `rl_p_detect` | **the detectability model's output: the probability that mass spectrometry would detect this peptide if it were presented.** Not a probability that it is presented, and not immunogenicity |
| `rl_tpm`, `rl_gene` | the abundance and gene the scorer actually used, after joining |
| `rl_expression_weight` | abundance mapped to a 0–1 weight |
| `rl_expression_denominator` | the TPM that normalised it (the highest in `--tpm` by default) |
| `score_term` | the "can be presented at all" term, chosen by `--binding-term` |
| `term_source` | which term that was: `presentation`, `p_bind` or `composite` |
| `score_presence` | `score_term × rl_expression_weight`. Rank by this for what is most likely present |
| `score_blindspot` | `score_term × (1 − rl_p_detect) × rl_expression_weight`. Rank by this for what MS would most likely miss |
| `rl_blind_spot_score` | the scorer's own blind-spot ranking, before `--binding-term` is applied |
| `rl_ms_bias_gap` | `rl_p_bind` minus the processing score: positive means binding outruns processing, which is where MS under-reports |
| `rl_tesla_gate` | 1 if the peptide clears the TESLA thresholds: affinity under 34 nM and TPM above 33 |
| `rl_seen_in_peptidome` | 1 if the peptide is in the bundled observed-peptidome set. For a novel class that is a red flag: it should not have been seen before |

## Helper scripts

| script | what it does |
| --- | --- |
| `make_transcriptome.py` | builds the six-frame reference FASTA from `--reference-gtf` and `--genome`, as a file instead of `--build-sixframe`. `--feature CDS` gives the coding-sequence-only version that `--six-frame-coding` searches |
| `known_junctions.py` | builds a normals junction panel from a GTEx `.gct` or your own STAR `SJ.out.tab` files |
| `select_abundance.py` | the group selection step on its own |
| `rank_candidates.py` | scoring and ranking only, for a candidate table you already have |
| `counts_to_tpm.py` | converts a raw count matrix to TPM using feature lengths from a GTF |
| `variant_peptides.py` | the variant class on its own |
| `fusion_peptides.py` | the fusion class on its own |
| `examples/make_examples.py` | rebuilds the example dataset, and documents how every file was constructed |
| `run_slurm.sh` | a worked SLURM submission script |

Each takes `--help`, and `python run_pipeline.py --help` prints every flag with
its meaning.

## As a Claude skill

`SKILL.md` is a Claude skill. Save it to your Claude skills, clone this
repository somewhere a shell can reach, run `setup.sh` once, then ask Claude to
run the pipeline and give it the path.

## More

`python run_pipeline.py --help` prints the full flag reference, and every run
writes `run_report.txt` and `MANIFEST.txt` describing what it did and what it
dropped. **[THIRD_PARTY.md](THIRD_PARTY.md)** lists the third-party models,
their licences and how to cite them.

## Licence

MIT, in [LICENSE](LICENSE). You may use, modify and redistribute this code,
commercially included, as long as the copyright notice stays with it. The
licence covers this repository only; the third-party models it calls carry
their own terms, listed in [THIRD_PARTY.md](THIRD_PARTY.md).
