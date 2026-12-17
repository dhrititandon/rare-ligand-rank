# rare-ligand-rank

Turn an assembled transcriptome into a ranked shortlist of HLA class-I peptide
candidates, so you can decide which ones are worth taking into the lab: which
to order for tetramer or multimer staining, which to chase by targeted mass
spectrometry, and which to leave out of a panel. It covers the candidates
canonical pipelines never generate, from novel splice junctions, intergenic
ORFs and non-coding ORFs, as well as annotated genes.

Candidates are scored on HLA binding, antigen generation, transcript abundance
and predicted mass-spec detectability, each in its own column. Every run writes
two rankings: one that penalises predicted detectability, for candidates mass
spectrometry would miss, and one that ignores it.

**It does not predict immunogenicity.** Nothing here says whether a T cell will
respond, and no column should be read that way.

Full documentation, including what each output file means, the caveats that
change how a ranking should be read, and third-party licences:
**[DOCUMENTATION.txt](DOCUMENTATION.txt)** and
**[THIRD_PARTY.md](THIRD_PARTY.md)**.

## Install, once

```bash
bash setup.sh
```

Creates `.venv/`, installs MHCflurry, numpy and pandas, downloads the MHCflurry
models, and runs both self-test suites. Needs outbound network once, for a
~200 MB model download; on a cluster run it on a login node. Both suites must
pass before a real run:

```bash
python selftest_novel.py          # 54 checks, candidate generation and selection
python tool/scripts/selftest.py   # 28 checks, the scoring model
```

## Run

```bash
source .venv/bin/activate
```

From a GTF and abundances:

```bash
python run_pipeline.py \
    --gtf             assembled.gtf \
    --reference-gtf   gencode.annotation.gtf.gz \
    --genome          GRCh38.primary_assembly.genome.fa.gz \
    --proteome        UP000005640_9606.fasta.gz \
    --tpm             tpm.tsv \
    --alleles         "HLA-A*02:01,HLA-B*07:02" \
    --patient         SAMPLE_ID \
    --build-sixframe \
    --known-junctions normals_junctions.tsv \
    --noncoding \
    --out-dir         run_SAMPLE_ID
```

With a mutant and a control instead of one abundance column, replace `--tpm`
with a sample matrix and two groups:

```bash
python run_pipeline.py \
    --matrix    tpm_matrix.tsv \
    --group     WT=sampleA,sampleC \
    --group     Mut=sampleD,sampleE \
    --test Mut --reference WT \
    --selection unique \
    ...
```

From a list of candidate peptides you already have, skipping generation:

```bash
python rank_candidates.py --input your_candidates.tsv --out-dir results
```

Run it once per sample: alleles and abundances are per-patient.

### As a Claude skill

`SKILL.md` is a Claude skill. Save it to your Claude skills, clone this
repository somewhere a shell can reach, run `setup.sh` once, then ask Claude to
run the pipeline and give it the path. It works anywhere Claude has a shell.

## Parameters

Every flag of `run_pipeline.py`, grouped. `python run_pipeline.py --help`
prints the same list.

### Inputs

| flag | meaning |
| --- | --- |
| `--gtf` `GTF` | your assembled GTF (StringTie, Scallop, …) |
| `--reference-gtf` `REFERENCE_GTF` | GENCODE/Ensembl annotation GTF |
| `--genome` `GENOME` | genome FASTA matching both GTFs |
| `--proteome` `PROTEOME` **(required)** | reference proteome FASTA, UniProt style with GN= in the headers. Used both for the annotated candidates and for the reference check. |
| `--tpm` `TPM` | TSV/CSV with a gene column and a TPM column. Not needed when `--matrix` and `--group` are given: the selection step writes it. |
| `--alleles` `ALLELES` **(required)** | comma-separated, MHCflurry nomenclature |
| `--patient` `PATIENT` | label for every row |
| `--out-dir` `OUT_DIR` | directory for every output of this run (default run1). Created if it does not exist. |

### Reference checks and normals

| flag | meaning |
| --- | --- |
| `--sixframe-fasta` `SIXFRAME_FASTA` | nucleotide FASTA for the six-frame reference check. Use the reference TRANSCRIPTOME, not the genome: six frames of the whole genome contain every novel peptide you are looking for, including the real ones, so checking against it drops everything. |
| `--build-sixframe` | build the transcript FASTA for the six-frame check from `--reference-gtf` and `--genome`, instead of supplying `--sixframe-fasta`. Written to the output directory and reused if it is already there. A few minutes on GRCh38; downloading the GENCODE transcript FASTA is faster, but this guarantees it matches the GTF you are diffing against. |
| `--known-junctions` `KNOWN_JUNCTIONS` | junctions seen in normal tissue, to subtract. Without this the novel-junction class is novel versus the annotation, not tumour-specific. |
| `--junction-coords` `{intron1,bed,exon}` | coordinate convention of `--known-junctions` (default intron1: STAR, regtools and GTEx). The run prints what fraction of reference junctions your file covers; if that is low, this is wrong. |

### Which candidates are generated

| flag | meaning |
| --- | --- |
| `--lengths` `LENGTHS` | peptide lengths to generate, comma-separated (default 9). 8, 10 and 11 are scored but far less well supported by the model's evidence. |
| `--min-tpm` `MIN_TPM` | ignore genes below this abundance (default 1.0). Also the threshold for a transcript to count as ON in group selection. |
| `--top-genes` `TOP_GENES` | how many of the most abundant annotated genes to tile (default 100). Runtime is roughly linear in this and the annotated class is by far the biggest, so raise it deliberately. |
| `--noncoding` | also tile ORFs from annotated non-coding transcripts (lincRNA, antisense, retained intron, pseudogene …). These are in the reference annotation, so no other class reaches them, and they have no annotated protein. Restricted to the genes in your `--tpm` table unless you override it, because tiling every lincRNA in GENCODE is tens of millions of peptides. |
| `--noncoding-genes` `NONCODING_GENES` | gene symbols to restrict the non-coding class to (default: the genes in `--tpm`) |
| `--noncoding-biotypes` `NONCODING_BIOTYPES` | comma-separated transcript biotypes for the non-coding class. Default: lincRNA, antisense, retained_intron, processed_transcript and the pseudogene classes. |
| `--no-novel` | skip the novel classes entirely: no GTF diff, no junction and no intergenic candidates. |
| `--no-annotated` | skip tiling the reference proteome, so only the novel and non-coding classes are produced. |
| `--no-intergenic` | keep the novel-junction class but drop the intergenic one. |
| `--in-frame-only` | keep only junction peptides whose frame agrees with the reference CDS (frame_support = reference_cds), dropping frameshift junctions. |
| `--min-orf-aa` `MIN_ORF_AA` | shortest de novo ORF, in amino acids, that the intergenic and non-coding classes will tile (default 20). |
| `--flank-width` `FLANK_WIDTH` | residues of flanking context emitted either side of a peptide, for the cleavage models (default 8). A peptide with only one flank known is scored without flanks, because a half-known flank inflates the processing score as badly as an empty one. |

### Selecting transcripts by sample group

| flag | meaning |
| --- | --- |
| `--matrix` `MATRIX` | abundance matrix, one row per gene or transcript and one column per sample. Replaces `--tpm`. |
| `--group` `NAME=s1,s2` | a sample group, e.g. `--group` Mut=sampleD,sampleE. Give it twice. Names must match the matrix header. |
| `--test` `TEST` | the group to select IN, e.g. Mut |
| `--reference` `REFERENCE` | the group to select AGAINST, e.g. WT |
| `--selection` `{differential,unique,either}` | differential: higher in `--test` by `--min-log2fc`. unique: on in `--test` and off in `--reference`. either: the union. |
| `--min-log2fc` `MIN_LOG2FC` | differential mode: smallest log2(test/reference) that counts (default 1.0, a doubling). |
| `--max-off-tpm` `MAX_OFF_TPM` | unique mode: a transcript counts as OFF in the reference only if every reference sample is at or below this (default 0.5). |
| `--min-group-samples` `MIN_GROUP_SAMPLES` | unique mode: how many `--test` samples must be on. Default all of them. |
| `--pseudocount` `PSEUDOCOUNT` | added to both group means before the ratio, so a zero denominator cannot give an infinite fold change (default 1.0 TPM). Raise it to be more conservative about low-abundance transcripts. |

### Antigen generation terms

| flag | meaning |
| --- | --- |
| `--processing-terms` | annotate candidates with the antigen-generation columns before ranking: proteasomal cleavage, signal-peptide origin and ERAP1 trimming. Implied by any of the four options below. |
| `--no-processing-terms` | skip the antigen-generation step entirely. |
| `--netcleave-repo` `NETCLEAVE_REPO` | path to your own NetCleave checkout, for the cleavage score. Not bundled: the paper states the code is open source but names no licence and the repository has no LICENSE file, so you supply it rather than having it redistributed to you. |
| `--proteasmm` `PROTEASMM` | ProteaSMM matrices (bundled). Gives the matched constitutive / immunoproteasome digest pair and their difference. Needs no download, so the generation step runs by default. |
| `--no-proteasmm` | skip the ProteaSMM pair. |
| `--uniprot-signal` `UNIPROT_SIGNAL` | UniProt signal-peptide and transmembrane annotation (bundled) |
| `--signalp` `SIGNALP` | SignalP 6.0 prediction_results.txt, for ORFs that are not in UniProt: the novel and non-coding classes. Without it those rows have no signal-peptide call and keep the cleavage constraint on. |
| `--orf-proteins` `ORF_PROTEINS` | FASTA of de novo ORF proteins keyed by orf_id, for placing a signal-peptide call inside the ORF. Defaults to the novel_orfs.faa this run writes, so you only need it when you bring your own. |
| `--no-signal-prediction` | do not predict signal peptides for the de novo ORFs. Those rows then keep the cleavage constraint, which is the conservative direction. |
| `--signal-threshold` `SIGNAL_THRESHOLD` | probability above which the bundled model calls a signal peptide. Default 0.9 because a positive call lifts the cleavage constraint and so pushes a row up the ranking: a false positive costs more than a miss. |
| `--erap1` `ERAP1` | TSV of patient, rs30187, rs27044. Without it the population-average activity is used for everyone. |

### Scoring and output

| flag | meaning |
| --- | --- |
| `--binding-term` `{p_bind,presentation,composite}` | what stands for 'can be presented at all'. presentation (default): MHCflurry's presentation score, affinity with C-terminal cleavage already folded in. p_bind: binding affinity alone. composite: affinity and a separate cleavage score, blended by `--weights`. |
| `--weights` `WEIGHTS` | MHC and cleavage weights for `--binding-term` composite |
| `--expression-cap` `EXPRESSION_CAP` | TPM at which the abundance term saturates. Default 'none': keep the whole range, normalised by the highest TPM in `--tpm`, which is a property of that table and so the same in every run against it. Give a positive number to reinstate a ceiling. |
| `--expression-denominator` `EXPRESSION_DENOMINATOR` | with `--expression-cap` none, the TPM that normalises the abundance term. Default: the highest TPM in `--tpm`, which is a property of your expression table and so identical in every run against it. Give a number to fix it across different tables too. |
| `--top` `TOP` | rows per top-N table (default 50) |
| `--ensemble-only` | write only the logistic+CNN ensemble tables, skipping the logistic-only (_noseqnet) copies. |

## Helper scripts

| script | what it does |
| --- | --- |
| `make_transcriptome.py` | builds the six-frame reference FASTA from `--reference-gtf` and `--genome`, if you would rather have it as a file than use `--build-sixframe` |
| `known_junctions.py` | builds a normals junction panel from a GTEx `.gct` file or from your own STAR `SJ.out.tab` files |
| `select_abundance.py` | the group selection step on its own, if you want the selected transcript table without running the pipeline |
| `rank_candidates.py` | scoring and ranking only, for a candidate table you already have |
| `run_slurm.sh` | a worked SLURM submission script |

Each takes `--help`.
