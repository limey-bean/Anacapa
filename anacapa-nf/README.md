# Anacapa Toolkit 2 (Nextflow)

A Nextflow rewrite of the Anacapa Toolkit's two modules, *Sequence QC and ASV
Parsing* and the *Anacapa Classifier*, for eDNA metabarcoding:

```
paired fastq.gz ─► QC (cutadapt) ─► primer sort ─► pairs / singletons
                                                       │
                     DADA2 per marker: merged, unmerged pairs, forward-only, reverse-only ASVs
                                                       │
                     bowtie2 (end-to-end, then local) vs the CRUX reference library
                                                       │
                     Bowtie2-BLCA ─► taxonomy tables by bootstrap confidence
```

The Anacapa method and output layout are kept. The pipeline runs the same way
on a laptop, a SLURM cluster or in the cloud, inside Docker, Apptainer or a conda
environment, and it no longer needs the Hoffman2 job templates,
`anacapa_config.sh`, fastx-toolkit or Python 2.

## Installation

You need Nextflow, Java and the tools. Use one of the following:

**A. conda (no admin rights needed; works on most university clusters).**
Install [Miniforge](https://github.com/conda-forge/miniforge) if you don't have
conda. Many HPC centres now ask for Miniforge rather than Anaconda/Miniconda
because of Anaconda's terms for its `defaults` channel. Miniconda, mamba and
micromamba also work, because the environment below uses only conda-forge and
bioconda.

```bash
git clone https://github.com/limey-bean/Anacapa.git
conda env create -f Anacapa/anacapa-nf/install/anacapa.yml    # about 1-5 minutes
conda activate anacapa
export PATH="$PWD/Anacapa/anacapa-nf/install:$PATH"             # adds the `anacapa` command

anacapa test                 # 12S example, in the current folder
anacapa --help
anacapa --input reads/ --db Anacapa_db/ --forward_primers F.txt --reverse_primers R.txt \
        --merge_lengths lengths.txt --outdir results
anacapa ... -profile slurm --slurm_queue <partition>            # on a SLURM cluster
```

Once Anacapa is on bioconda, this becomes `conda create -n anacapa -c conda-forge -c bioconda anacapa`
(the recipe is in `install/conda-recipe/`).

`anacapa` passes every option to `nextflow run`. Inside the conda environment
all tools are already on PATH, so no software profile is needed.

**B. Containers.** Build the image once and add `-profile docker` (or
`apptainer`/`singularity` on clusters):
`docker build --platform linux/amd64 -t anacapa-nf:2.0.0 -f containers/Dockerfile .`

**C. Let Nextflow create the environment.** With only Nextflow installed,
`-profile conda` or `-profile mamba` builds the tool environment from
`environment.yml` on the first run.

## Quick start

```bash
# 1. Nextflow (needs Java 17+)
curl -s https://get.nextflow.io | bash

# 2. software: see Installation above (conda environment, container, or -profile conda)
docker build --platform linux/amd64 -t anacapa-nf:2.0.0 -f containers/Dockerfile .

# 3. run
nextflow run main.nf -profile docker \
    --input /path/to/fastq_folder \
    --db /path/to/Anacapa_db \
    --forward_primers forward_primers.txt \
    --reverse_primers reverse_primers.txt \
    --merge_lengths metabarcode_loci_min_merge_length.txt \
    --adapter nextera --platform MiSeq \
    --outdir results
```

Add `-resume` to rerun only the steps whose inputs or settings changed: for
example, changing `--min_identity` reruns only BLCA and the tables.

**Test run** (the 12S example in this repository, 2 samples; about a minute on 2 CPUs):

```bash
tests/run_test.sh                            # tools on PATH
tests/run_test.sh -profile docker -resume    # with the container; any profile is combined with 'test'
# the same without the script (after the first run has unpacked the 12S library):
nextflow run main.nf -profile test,docker -resume
```

## Inputs

| parameter | what it is |
|---|---|
| `--input` | Folder of paired `fastq.gz` files matching `--reads_glob` (default `*_R{1,2}_001.fastq.gz`), **or** a CSV with columns `sample,fastq_1,fastq_2`. |
| `--forward_primers`, `--reverse_primers` | FASTA files, one primer per marker. The header is the marker name and must match in both files, in `--merge_lengths` and in `--db`. |
| `--merge_lengths` | Anacapa's `metabarcode_loci_min_merge_length.txt` format: `LENGTH_12S="196"`. Used to decide which non-merging pairs to keep (below). |
| `--db` | Reference folder laid out like `Anacapa_db` (make one from [rCRUX](https://github.com/CalCOFI/rCRUX) output with `anacapa_build_db.py --marker CO1 --db Anacapa_db --fasta CO1_derep_and_clean.fasta --taxonomy CO1_derep_and_clean_taxonomy.txt`): `<db>/<marker>/<marker>_bowtie2_database/<marker>_bowtie2_index.*` and `<db>/<marker>/<marker>_fasta_and_taxonomy/<marker>_taxonomy.txt` (and `<marker>_.fasta`). Markers without a library are carried through as Unclassified, with a warning. |

**Marker names must be identical everywhere.** `CO1` in the primer files
needs `LENGTH_CO1`, `<db>/CO1/` and `CO1_bowtie2_index`. The pipeline stops
with a message if the primer files disagree or a length is missing.

Sample names are taken from the file names, with `_` replaced by `-` as in Anacapa.

## Outputs

```
results/
  <marker>/
    <marker>dada2_out/        nochim_merged<M>.txt/.fasta, nochim_unmerged<M>.txt + F/R .fasta,
                              nochim_forward<M>.*, nochim_reverse<M>.*
    <marker>bowtie2_out/      <M>_<type>.sam, <M>_<type>.blca.out, <M>_<type>.blca_details.tsv
    <marker>_taxonomy_tables/
      <M>_ASV_taxonomy_brief.txt
      <M>_ASV_taxonomy_detailed.txt      sequences, counts, taxonomy, confidences, accessions and
                                         classifier diagnostics (hits, best identity / coverage)
      Summary_by_percent_confidence/<c>/<M>_ASV_raw_taxonomy_<c>.txt
      Summary_by_percent_confidence/<c>/<M>_ASV_sum_by_taxonomy_<c>.txt
  run_info/
    read_tracking_qc.tsv      reads per sample and marker: pairs, forward-only, reverse-only
    read_tracking_dada2.tsv   input / filtered / denoised / merged / non-chimeric per sample
    cutadapt_logs/, primers/
  pipeline_info/              Nextflow report, timeline, trace
```

These are the same files Anacapa wrote, with three changes:

- Sample columns keep their names, without R's `X` prefix and `.` substitution.
- Unclassified ASVs are labelled `Unclassified` in the summed tables, not `NA`.
- Ranks below the confidence cutoff are left empty.

## Parameters

Defaults reproduce Anacapa's settings unless noted.

**QC**

| parameter | default | notes |
|---|---|---|
| `--adapter` | `nextera` | `nextera`, `truseq`, `NEBnext` |
| `--platform` | `MiSeq` | sets the 3' trims: MiSeq 20 / 50, HiSeq 10 / 25 |
| `--trim_f`, `--trim_r` | from platform | bases cut from the 3' end of R1 / R2 |
| `--qc_error`, `--primer_error` | 0.3, 0.3 | cutadapt error rates for adapters and primer sorting |
| `--primers_anchored` | true | primer must start the read |
| `--quality_trim` | `fastx` | `fastx` reproduces `fastq_quality_trimmer -t 35 -l 100` exactly; `cutadapt` uses cutadapt's stricter algorithm |
| `--min_quality`, `--min_length` | 35, 100 | |

**DADA2**

| parameter | default | notes |
|---|---|---|
| `--read_types` | `merged,unmerged,forward,reverse` | which ASV types to make and classify |
| `--max_ee` | 2 | |
| `--min_overlap`, `--max_mismatch` | 20, 2 | for merging pairs |
| `--min_asv_abundance` | 0 | keep ASVs seen more than this many times |

Pairs that fail to merge are kept as **unmerged** ASVs only if the two reads
together are shorter than the marker's `LENGTH_<marker>`, meaning the amplicon
is too long for them to overlap. Longer pairs should have merged, so they are
dropped as errors. This is Anacapa's rule.

**Classifier**

| parameter | default | notes |
|---|---|---|
| `--min_identity` | 0.8 | Anacapa `-b` |
| `--identity_metric` | `aligned` | `aligned` = matches / aligned columns, counting every inserted and deleted base (close to Anacapa ≥ 2019 and Tourmaline, which ignored insertions); `query` = matches / query length (Anacapa 2018). Deleted reference bases don't lower `query` identity, so a hit with a long deletion can pass `query` and fail `aligned` |
| `--min_coverage` | 0.8 | fraction of the query inside the alignment; for pairs, of **each** mate. Replaces Anacapa `-p`/`-l`, which compared reference length to query length |
| `--blca_region` | `shared` | `shared`: score hits on the query positions they all cover; `query`: whole query, uncovered bases count as gaps (old behaviour) |
| `--blca_aligner` | `sam` | `sam`: alignment columns from bowtie2's CIGAR and MD tags; `muscle`: realign each query with MUSCLE (old behaviour, slower) |
| `--bootstraps` | 100 | |
| `--match_score`, `--substitution_score`, `--gap_score` | 1, −2, −2.5 | see "Scoring" below |
| `--lineage` | `consistent` | `independent` = old per-rank majority |
| `--seed` | 1 | DADA2 and BLCA are seeded; reruns give identical results |
| `--legacy` | false | `2019`, `2018` or `fixed`: reproduce Anacapa 1.x (see below) |
| `--bowtie2_k`, `--bowtie2_max_insert` | 100, 2000 | |
| `--confidence_cutoffs` | `40,50,…,100` | one summary table per cutoff |
| `--truncate` | `keep_passing` | `keep_passing`: keep every rank at or above the cutoff (Anacapa); `lowest_passing`: stop at the first rank below it (Tourmaline). With `--lineage consistent` the two give the same result |

**Resources**: `--max_cpus` (4), `--max_memory` (`8.GB`), `--max_time`. Use
`-profile slurm --slurm_queue <name>` on a cluster. Combine profiles with commas,
e.g. `-profile slurm,apptainer`.

## Legacy mode: reproducing Anacapa 1.x results

To compare with earlier analyses, or to rerun a published dataset the way it was
first run, use `--legacy` (or `-profile legacy`, which means `--legacy 2019`):

```bash
nextflow run main.nf -profile docker,legacy ...          # Anacapa 1.x, former New-Master branch (2019 onward)
nextflow run main.nf -profile docker --legacy 2018 ...   # the 2018 Zenodo / container release
```

| `--legacy` | reproduces | identity filter (`--min_identity`, old `-b`) |
|---|---|---|
| `2019` | 1.x on the former New-Master branch, March 2019 onward | matches / aligned columns, but **not applied** (the `if`/`elif` bug), plus the soft-clip filter |
| `2018` | commit a439817, August 2018: the release in the Zenodo archive that the anacapa-container uses | matches / ASV length, applied |
| `fixed` | the same, with the bug fixed | matches / aligned columns, applied, plus the soft-clip filter |

Every legacy version also restores these 1.x behaviours:

- **The original classifier.** It runs as `bin/anacapa_blca_legacy.py`, ported to Python 3. With the same seed, its output is byte-identical to the original 1.x (New-Master) script. That script classifies unmerged pairs on the first mate only, realigns hits with MUSCLE against full references, and picks each rank independently.
- **The length filter.** `--legacy_min_length_ratio` (old `-p`/`-l`, default 0.8) compares reference length with ASV length.
- **Forward-only and reverse-only ASVs are tabled from dereplicated reads**, not denoised.
- **bowtie2 flags for unmerged pairs** are the old ones, with the default 500 bp maximum fragment.
- **Summary-table formatting.** Unclassified ASVs are written as `NA` in the summed tables, and `;;` becomes `;NA;`.

QC is the same in every mode, because the defaults already reproduce Anacapa's QC.

Legacy mode can't bring back the old software versions. DADA2 is 1.26+ rather
than 1.6, and cutadapt 4/5 rather than 1.16, so read counts per ASV can differ
slightly. Results also depend on the reference library version. On the 12S
example, legacy mode gives the same taxa as Anacapa's expected output with one
exception: *Leuresthes tenuis* in place of *Odontesthes*, which comes from the
newer 12S library (issue #60). It also gives the same 7 un-denoised forward
ASVs and the same table layout. The bootstrap is seeded (`--seed`), so legacy
runs are reproducible, which the original runs were not.

## What changed in the classifier, and why

**Unmerged pairs are classified on both reads.** In `blca_from_bowtie.py`,
bowtie2 reports a read pair as two SAM lines with the same name. The script kept
the sequence from the first line only and counted the second mate's reference
again as a hit. Each unmerged pair was therefore classified on one read,
realigned with MUSCLE against full-length references. Now a reference is a
candidate only if both mates align to it as a proper pair, and identity, coverage
and the bootstrap use both reads.

**Candidates are compared on the region they all cover.** When a read is
realigned against whole references, the score depends on how far each reference
extends past the read: a shorter reference collects gap penalties that a longer
one doesn't. Reference length then decides the vote, and that is how F-only,
R-only and unmerged reads ended up with taxonomy that changed with the
reference library. With `--blca_region shared`, every candidate is scored on the
query positions that all candidates cover. Hits that would shrink that region
below `--min_coverage` are dropped, lowest-scoring first.

**The `-b` filter works.** The 2019 soft-clipping change turned the identity
test into an `if` that the next `elif` overrode. Hits below `-b` were kept, so
`-b` had no effect.

**Lineages are consistent.** The old code picked the best taxon at each rank
independently, which can give combinations like *order Lutjaniformes / family
Lutjanidae / genus Scombrops / species Microcanthus strigatus*. Now each rank is
chosen among hits that agree with the ranks above it, so confidence never rises
toward species.

**Scoring.** The penalties are named for what they score. BLCA's code applied
its "mismatch" value to gap columns and its "gap" value to base substitutions,
so Anacapa's effective scoring was substitution −2 and gap −2.5. Those are the
defaults here.

**Speed.** With `--blca_aligner sam` no MUSCLE run is needed per ASV, and the
bootstrap is vectorised. On the 12S example ASVs it was about 10× faster than
the old script.

### Validation (12S example, `tests/`)

| test | old Anacapa BLCA | this pipeline |
|---|---|---|
| merged + forward ASVs from the expected output, same SAM | — | same genus and species on every classified ASV; confidences within bootstrap noise, except merged_12S_1, which is ambiguous (old: inconsistent lineage at 25–37%) |
| merged ASVs split into non-overlapping F/R pairs: same species as the full ASV | 6 of 11 | 11 of 11 |
| reads trimmed so pairs cannot overlap (full pipeline, `--trim_f 110 --trim_r 110`): unmerged ASV gets the species of the merged ASV it came from | 6 of 12 | 11 of 12; the miss is merged_12S_1 |
| CIGAR/MD decoding vs pysam, 4,515 alignments incl. reverse strand, indels, local mode | — | identical |
| QC vs the expected Anacapa output | — | the same 993 pairs and 5 F singles; 982/993 R1 and 992/993 R2 reads identical (the rest differ by cutadapt 1.16 vs 5.x adapter matching) |
| DADA2 merged ASVs vs the expected output | — | the same 16 ASVs; 13 with identical counts; the rest differ by DADA2 1.6 vs 1.38 |

## Other fixes carried over from Anacapa 1.x

- **Forward-only and reverse-only ASVs are denoised.** The old R script built
  their table from dereplicated reads, so every unique read became an ASV.
- **DADA2 version:** any DADA2 ≥ 1.6 is accepted, instead of exactly 1.6.0.
- **No installs at run time:** nothing is installed from `biocLite`, GitHub or
  `seqRFLP` while the pipeline runs.
- **Threads:** bowtie2 uses the CPUs Nextflow gives it, instead of a fixed 120.
- **NEBnext** works. The old toolkit had no NEBnext forward-adapter file.

## Known differences from Anacapa 1.x results

- **DADA2 version:** DADA2 1.26+ instead of 1.6, and cutadapt 4/5 instead of
  1.16. Expect slightly different read counts per ASV.
- **Reference database:** the 12S expected output in this repository was made
  with an older 12S library than `12S_Oct2019.zip`, so some hit lists and
  confidences differ for that reason too.

## Repository layout

```
main.nf                 workflow
modules/                qc.nf, dada2.nf, classify.nf, summary.nf
bin/                    anacapa_primers.py, anacapa_quality_trim.py, anacapa_sort_pairs.py,
                        anacapa_dada2.R, anacapa_blca.py, anacapa_summarize.py,
                        anacapa_build_db.py (reference library from rCRUX or other FASTA + taxonomy),
                        anacapa_blca_legacy.py (Anacapa 1.x classifier, for --legacy)
conf/                   base.config (resources, output locations), test.config
containers/Dockerfile   image with every tool
environment.yml         tool environment for -profile conda / mamba
install/                anacapa.yml (full conda install incl. Nextflow), anacapa (launcher),
                        conda-recipe/ (bioconda recipe)
tests/                  run_test.sh, compare_blca.py, test_sam_parsing.py
```

`bin/anacapa_blca.py` also runs on its own (`anacapa_blca.py --help`). It reads
bowtie2 SAM files, so Tourmaline or other pipelines can use the same classifier.
