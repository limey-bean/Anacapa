<p align="center">
<img src="Anacapa_logo.png" height="250" width="500">
</p>

# The Anacapa Toolkit
### last updated December 2026 (Anacapa Toolkit 2)

#### Written by Emily Curd (eecurd@g.ucla.edu), Jesse Gomer (jessegomer@gmail.com), Gaurav Kandlikar (gkandlikar@ucla.edu), Zack Gold (zjgold@ucla.edu), Max Ogden (max@maxogden.com), Lenore Pipes (lpipes@berkeley.edu), and Baochen Shi (biosbc@gmail.com).

#### Developed at UCLA for the University of California Conservation Consortium's CALeDNA Program (http://www.ucedna.com/)

> **Anacapa Toolkit 2** is a Nextflow version of the Sequence QC and Classifier modules, in [`anacapa-nf/`](anacapa-nf/). It runs on a laptop or a cluster with conda, Docker or Apptainer, fixes known bugs in the 1.x classifier, and has a legacy mode that reproduces 1.x results. The original 1.x scripts are still in [`Anacapa_db/`](Anacapa_db/); their documentation is in [`Anacapa_db/README.md`](Anacapa_db/README.md).

## Introduction
__Anacapa__ is an eDNA toolkit that allows users to build comprehensive reference databases and assign taxonomy to raw multilocus metabarcode sequence data. It addresses longstanding needs of the eDNA community for modular informatics tools, comprehensive and customizable reference databases, flexibility across high-throughput sequencing platforms, fast multilocus metabarcode processing, and accurate taxonomic assignment. The __Anacapa__ toolkit processes eDNA reads and assigns taxonomy using existing software or modifications to existing software. This modular toolkit is designed to analyze multiple samples and metabarcodes simultaneously from any Illumina sequencing platform. A significant advantage of the __Anacapa__ toolkit is that it does not require that paired reads overlap, or that both reads in a pair pass QC. Taxonomy results are generated for all read types and the user can decide which read types they wish to retain for downstream analysis.

## What's new in Anacapa Toolkit 2

* **Runs anywhere.** One Nextflow pipeline replaces the shell scripts, `anacapa_config.sh` and the Hoffman2 job templates. It runs on a laptop, on SLURM or other clusters, or in the cloud, and installs with conda (no admin rights needed), Docker or Apptainer.
* **Unmerged read pairs are classified on both reads.** The 1.x classifier used only the first read of each unmerged pair. Candidate references are now compared on the part of the ASV they all cover, so reference length no longer biases the taxonomy of unmerged, forward-only and reverse-only ASVs.
* **The `-b` identity filter works again.** A 2019 change had turned it off.
* **Forward-only and reverse-only ASVs are denoised.** In 1.x they were the unique reads.
* **Faster and reproducible.** Taxonomic assignment no longer realigns every ASV with MUSCLE: on a 21,000-ASV CO1 dataset it took about a minute, against 11 minutes to 2 hours for the 1.x classifier. The bootstrap is seeded, so reruns give identical results.
* **Lineages are always consistent**, and confidence never increases from genus to species.
* **Current software:** cutadapt 4+, DADA2 1.26+, Python 3, R 4. fastx-toolkit and Python 2 are no longer needed.
* **Legacy mode** (`--legacy 2019` or `--legacy 2018`) reproduces Anacapa 1.x results for comparison with earlier analyses.

## High level overview

__Anacapa__ includes four modules:

1) building reference libraries using [__rCRUX__](https://github.com/CalCOFI/rCRUX) (formerly CRUX)
2) running quality control (QC) and assigning Amplicon Sequence Variants (ASV) using DADA2 (Sequence QC and ASV Parsing),
3) assigning taxonomy using Bowtie 2 and a Bowtie 2 specific Bayesian Least Common Ancestor (BLCA) (Assignment), and
4) running exploratory data analysis and generating ecological diversity summary statistics for a set of samples using [ranacapa](https://f1000research.com/articles/7-1734/v1).

Anacapa Toolkit 2 runs modules 2 and 3. rCRUX and ranacapa are separate R packages.

<p align="center">
<img src="Anacapa_hex copy.png" height="250" width="250">
</p>

#### Step 1: rCRUX: Creating Reference libraries Using eXisting tools

Reference libraries are now built with [__rCRUX__](https://github.com/CalCOFI/rCRUX) (Curd et al. 2024), an R package that reimagines the original CRUX module of the Anacapa Toolkit. For installation and full instructions, see the rCRUX repository. Like CRUX, rCRUX relies on sequence homology and PCR primer compatibility, not keyword searches, so libraries are not limited by user-supplied metadata. Briefly, rCRUX finds seed sequences for a primer pair by in silico PCR, uses BLAST to gather related sequences from the NCBI nucleotide database, then dereplicates them and collapses ambiguous taxonomy to the lowest common agreement. The final output is a FASTA file and a taxonomy file for the metabarcode.

To use an rCRUX library with Anacapa, convert it to an Anacapa library, which also builds the Bowtie 2 index:

```bash
anacapa_build_db.py --marker CO1 --db Anacapa_db \
    --fasta CO1_derep_and_clean.fasta --taxonomy CO1_derep_and_clean_taxonomy.txt --threads 4
```

`--marker` must match the metabarcode name in your primer files. The same command works for any reference FASTA plus a taxonomy file (sequence ID, a tab, then the lineage separated by `;`), so custom sequences or other databases can be used as well.

Prebuilt libraries made with the original CRUX (12S - MiFish, 16S - EMP, 18S V4, 18S V8-9, 18S - EMP, PITS - Plant ITS2, CO1 and FITS - Fungal ITS) [see Table 1] are archived on Dryad with the Anacapa paper ([doi:10.5061/dryad.mf0126f](https://doi.org/10.5061/dryad.mf0126f)) and on [Google Drive](https://drive.google.com/drive/folders/0BycoA83WF7aNOEFFV2Z6bC1GM1E?usp=sharing). They are already in Anacapa format. They date from 2018-2019, so a library built with rCRUX will include more recent GenBank sequences.

<p align="center">
<img src="/figures-and-tables-for-the-Github/Table_1.png">
</p>

**A library only covers the amplicon it was built for.** If your primers target a different region of a gene (for example a different 16S hypervariable region, or a different part of CO1), your ASVs may not align to a prebuilt library at all. In that case, build a library for your primers with rCRUX.

#### Step 2: Sequence QC and ASV Parsing using DADA2

<p align="center">
<img src="dada2_QC_flow.png" height="600" width="300">
</p>

This step conducts standard sequence QC and generates amplicon sequence variants (ASVs) from Illumina data using **DADA2** (Callahan et al. 2016). ASVs are a solution to identifying biologically informative unique sequences in metabarcoding samples that replaces the operational taxonomic unit (OTU) framework. Unlike OTUs, which cluster sequences using an arbitrary sequence similarity (e.g. 97%), ASVs are unique sequence reads determined using Bayesian probabilities of known sequencing error. These unique sequences can be as little as 2 bp different, providing improved taxonomic resolution and an increase in observed diversity. Please see Callahan et al. 2016 and Amir et al. 2017 for further discussion.

A key advantage of the __Anacapa__ toolkit is that it can simultaneously process raw fastq reads for samples with single or multiple metabarcode targets generated on Illumina HiSeq and MiSeq machines. Not all samples need to contain reads for each metabarcode, so users can combine multiple projects or targets on the same sequencing run while only running the pipeline once.

__Anacapa__ takes raw **demultiplexed** Illumina fastq reads (each sample has a pair of forward and reverse fastq files). **cutadapt** (Martin 2011) removes sequencing adapters from the 5' ends of reads, and sequencing adapters and primers from the 3' ends of reads that run through the amplicon. Reads are then quality trimmed from the 3' end and kept if they are at least 100 bp long. The trimming rule is the same as fastx-toolkit's `fastq_quality_trimmer` at Q ≥ 35 (Gordon and Hannon 2010), which Anacapa 1.x used. **cutadapt** then sorts reads by metabarcode primer, removes the primer, and trims additional base pairs from the 3' end of reads to increase quality going into **DADA2**. Reads are then sorted into read pairs and unpaired forward and unpaired reverse reads, which are passed separately into **DADA2**, where sequences are filtered, denoised, merged (where possible), and chimeric sequences are removed.

Read pairs that do not merge are kept as *unmerged* ASVs when the two reads together are shorter than the metabarcode's expected length (`--merge_lengths`), meaning the amplicon is too long for them to overlap.

The input is raw Illumina metabarcode sequence data (`*.fastq.gz`), and the outputs are ASV tables (ASV sequences and counts per sample) for each metabarcode and read type.

#### Step 3: Taxonomic Assignment using Bowtie 2 and BLCA

<p align="center">
<img src="Anacapa_class_flow.png" height="400" width="400">
</p>

This module assigns taxonomy to ASVs using **Bowtie 2** (Langmead and Salzberg 2012) and a Bowtie 2 specific **Bayesian Least Common Ancestor** (**BLCA**) algorithm. **Anacapa** considers paired merged, paired unmerged, and unpaired sequencing reads, so a fast and flexible read aligner such as Bowtie 2 is required to handle all four read types.

All ASVs are first globally (end-to-end) aligned against the reference library using **Bowtie 2**. Any ASV that fails to align is then aligned locally. The best hits (up to 100) are then processed with **BLCA** to assign taxonomy. The Bowtie 2 BLCA algorithm was adapted from https://github.com/qunfengdong/BLCA (Gao et al. 2017). Hits are filtered by identity and query coverage. Each ASV is scored against each remaining hit, and the reliability of each taxonomic rank is evaluated with bootstrap confidence scores. Unmerged pairs are scored on both reads together.

The output is a taxonomy table for each metabarcode, plus summary tables at each bootstrap confidence cut-off (40 to 100 by default).

#### Step 4: ranacapa: Data exploration

[ranacapa](https://github.com/gauravsk/ranacapa) (Kandlikar et al. 2018) conducts exploratory data analysis on __Anacapa__ output, to provide a first look at sequencing depth, taxonomic assignments, and diversity. This analysis is not meant for publication, but as a first visualization of your data. It is helpful for identifying glaring errors or contamination, and patterns worth investigating further through more robust analysis. We highly encourage data exploration before further analysis, as different parameters within the **Anacapa** pipeline may produce differences in downstream results, and these parameters will vary by project, stringency of taxonomic assignment, and users' opinions. The `*_ASV_raw_taxonomy_<cutoff>.txt` tables, together with a metadata table whose first column is sample names, are the input for ranacapa.

# Installing the Anacapa Toolkit

You need Nextflow, Java and the tools that Anacapa uses. Choose one of the following.

**A. conda (recommended; no admin rights needed, works on most university clusters).**
Install [Miniforge](https://github.com/conda-forge/miniforge) if you don't already have conda. Many HPC centres now ask users to install Miniforge rather than Anaconda or Miniconda, because of Anaconda's license terms for its `defaults` channel. Miniconda, mamba and micromamba also work, because the Anacapa environment uses only the conda-forge and bioconda channels.

```bash
git clone https://github.com/limey-bean/Anacapa.git
conda env create -f Anacapa/anacapa-nf/install/anacapa.yml
conda activate anacapa
export PATH="$PWD/Anacapa/anacapa-nf/install:$PATH"    # adds the `anacapa` command
anacapa test                                            # runs the 12S example in the current folder
```

**B. Containers.** Build the image once, then add `-profile docker` (or `-profile apptainer` / `-profile singularity` on clusters) to any run:

```bash
cd Anacapa/anacapa-nf
docker build --platform linux/amd64 -t anacapa-nf:2.0.0 -f containers/Dockerfile .
```

**C. Nextflow only.** With only Nextflow installed, add `-profile conda` (or `-profile mamba`) to a run. Nextflow creates the tool environment from `environment.yml` the first time.

The pipeline runs on macOS (Intel and Apple Silicon) and Linux. On Windows, use WSL.

# Running Anacapa

```bash
anacapa --input /path/to/fastq_folder \
        --db /path/to/Anacapa_db \
        --forward_primers forward_primers.txt \
        --reverse_primers reverse_primers.txt \
        --merge_lengths metabarcode_loci_min_merge_length.txt \
        --adapter nextera --platform MiSeq \
        --outdir results
```

`anacapa` passes every option to `nextflow run`, so the same command works as `nextflow run Anacapa/anacapa-nf/main.nf ...`. Useful additions:

* `-resume` reruns only the steps whose inputs or settings changed. For example, after changing `--min_identity` only taxonomic assignment and the tables are rerun.
* `-profile slurm --slurm_queue <partition>` sends each step to a SLURM cluster as a separate job. Combine it with a container profile if needed: `-profile slurm,apptainer`.
* `--max_cpus 8 --max_memory 16.GB` sets the most any one step may use (defaults: 4 CPUs, 8 GB).
* `anacapa --help` lists the main options. Every parameter is described in [`anacapa-nf/README.md`](anacapa-nf/README.md).

A complete set of example input files, and the output Anacapa 1.x produced from them, is in [`Example_data/`](Example_data/). `anacapa test` runs that 12S example.

## Inputs

* **`--input`**: a folder of demultiplexed paired fastq files named like `<sample>_R1_001.fastq.gz` / `<sample>_R2_001.fastq.gz` (change the pattern with `--reads_glob`, e.g. `'*_R{1,2}.fastq'` for uncompressed files), or a CSV file with columns `sample,fastq_1,fastq_2`.
* **`--forward_primers`, `--reverse_primers`**: fasta files with one primer per metabarcode; the header is the metabarcode name. Defaults for the CALeDNA primer sets are in `Anacapa_db/forward_primers.txt` and `Anacapa_db/reverse_primers.txt`: 12S (MiFish-U), 16S (V4: 515F and 806R), 18S (V9: Euk_1391f and EukBr), PITS (Plant ITS2: ITS-S2F and ITS-S3R), CO1 (mlCOIintF and jgHCO2198) and FITS (Fungal ITS: ITS5 and 5.8S). See Table 1.
* **`--merge_lengths`**: the minimum length for paired reads to overlap, per metabarcode (length of the locus − primer length + 20 bp), e.g. `LENGTH_16S="235"`. Allow for length variation in your amplicon (e.g. 18S 1389f-1510r is ~260 ± 50 bp). The defaults are in `Anacapa_db/metabarcode_loci_min_merge_length.txt`.
* **`--db`**: a folder of reference libraries, one folder per metabarcode: `<db>/<metabarcode>/<metabarcode>_bowtie2_database/` and `<db>/<metabarcode>/<metabarcode>_fasta_and_taxonomy/`. `anacapa_build_db.py` makes this layout from rCRUX output (see Step 1). The prebuilt libraries already have it, so `Anacapa_db/` can be used directly once they are unzipped into it.
* **`--adapter`**: `nextera`, `truseq` or `NEBnext`. **`--platform`**: `MiSeq` or `HiSeq`, which sets how many bases are trimmed from the 3' ends.

> It is **VERY IMPORTANT** that the primer and length files reflect your data set. Only list the metabarcodes you sequenced: if primer sets share sequence, reads may be sorted into a metabarcode that is not in your data, and every extra primer slows the run.
> Metabarcode names must be **identical** everywhere: `CO1` in the primer files needs `LENGTH_CO1` and a `CO1` folder in `--db`. "COI" and "CO1" are different names.

## Outputs

```
results/
  <metabarcode>/
    <metabarcode>dada2_out/        ASV tables and fasta files: merged, unmerged (F and R), forward, reverse
    <metabarcode>bowtie2_out/      Bowtie 2 alignments and BLCA results
    <metabarcode>_taxonomy_tables/
      <metabarcode>_ASV_taxonomy_brief.txt      ASV, counts per sample, taxonomy, confidence per rank, NCBI accessions
      <metabarcode>_ASV_taxonomy_detailed.txt   as above plus ASV sequences, read type, best identity and coverage
      Summary_by_percent_confidence/<cutoff>/
        <metabarcode>_ASV_raw_taxonomy_<cutoff>.txt     each ASV with its taxonomy at that confidence
        <metabarcode>_ASV_sum_by_taxonomy_<cutoff>.txt  counts per taxon per sample
  run_info/                        read counts through QC and DADA2, cutadapt logs, primer files
  pipeline_info/                   run report, timeline and resource use
```

## Options for Anacapa 1.x users

| Anacapa 1.x | Anacapa Toolkit 2 |
|---|---|
| `anacapa_QC_dada2.sh` then `anacapa_classifier.sh` | one command: `anacapa ...` |
| `anacapa_config.sh`, `-l` (local), `-u` (HPC user), `-k` (job header) | not needed; `-profile slurm` for a cluster, `-c my.config` for custom cluster settings |
| `-i`, `-o`, `-d` | `--input`, `--outdir`, `--db` |
| `-a`, `-t` | `--adapter`, `--platform` |
| `-f`, `-r`, `-e` (QC) | `--forward_primers`, `--reverse_primers`, `--merge_lengths` |
| `-g` (uncompressed reads) | `--reads_glob '*_R{1,2}_001.fastq'` |
| `-c`, `-p` (QC cutadapt errors) | `--qc_error`, `--primer_error` |
| `-q`, `-m` | `--min_quality`, `--min_length` |
| `-x`, `-y` (bases trimmed from the 3' end of F and R reads) | `--trim_f`, `--trim_r` |
| `-b` (QC: occurrences to keep an ASV) | `--min_asv_abundance` |
| `-b` (classifier: minimum identity) | `--min_identity` |
| `-p` (classifier: reference length / query length) | `--min_coverage`, which is true query coverage; the old filter is `--legacy_min_length_ratio` in legacy mode |
| `-c` (confidence cut-offs) | `--confidence_cutoffs 40,50,60,70,80,90,95,100` |
| `-n` | `--bootstraps` |
| `-m`, `-f`, `-g` (alignment scores) | `--match_score`, `--gap_score`, `--substitution_score`. In 1.x, `-f` ("mismatch") was applied to gaps and `-g` ("gap") to substitutions; the defaults keep that scoring |

## Legacy mode: reproducing Anacapa 1.x results

To compare with earlier analyses, add `--legacy`:

* `--legacy 2019` (or `-profile legacy`): Anacapa 1.x as on the former New-Master branch, March 2019 onward. In this version the `-b` identity filter has no effect.
* `--legacy 2018`: the August 2018 release in the Zenodo archive used by the Anacapa Singularity container. `-b` is applied, with identity = matches / ASV length.
* `--legacy fixed`: the same, with the `-b` bug fixed.

Legacy mode runs the original classifier and restores the other 1.x behaviours. It cannot bring back the old versions of DADA2 and cutadapt, so read counts per ASV may differ slightly. See [`anacapa-nf/README.md`](anacapa-nf/README.md#legacy-mode-reproducing-anacapa-1x-results) for details.

## The original Anacapa 1.x scripts

The 1.x shell scripts (`anacapa_QC_dada2.sh`, `anacapa_classifier.sh`) are still in [`Anacapa_db/`](Anacapa_db/), with fixes for the bugs listed above. They are no longer developed. Their documentation, including dependencies and the Hoffman2 notes, is in [`Anacapa_db/README.md`](Anacapa_db/README.md). The [Anacapa Singularity container](https://github.com/datproject/anacapa-container) runs the August 2018 version.

# Citing Anacapa

Curd EE, Gold Z, Kandlikar GS, Gomer J, Ogden M, O'Connell T, Pipes L, Schweizer TM, Rabichow L, Lin M, Shi B, Barber PH, Kraft N, Wayne R, Meyer RS (2019). Anacapa Toolkit: An environmental DNA toolkit for processing multilocus metabarcode datasets. *Methods in Ecology and Evolution* 10(9): 1469–1475. https://doi.org/10.1111/2041-210X.13214

If you build libraries with rCRUX, please cite Curd et al. 2024. Please also cite the tools Anacapa uses: cutadapt (Martin 2011), DADA2 (Callahan et al. 2016), Bowtie 2 (Langmead and Salzberg 2012), BLCA (Gao et al. 2017), Nextflow (Di Tommaso et al. 2017), and ranacapa (Kandlikar et al. 2018) if you use it.

## References

* Amir A et al. (2017) Deblur rapidly resolves single-nucleotide community sequence patterns. *mSystems* 2: e00191-16.
* Callahan BJ et al. (2016) DADA2: High-resolution sample inference from Illumina amplicon data. *Nature Methods* 13: 581–583.
* Curd EE, Gal L, Gallego R, Silliman K, Nielsen S, Gold Z (2024) rCRUX: A rapid and versatile tool for generating metabarcoding reference libraries in R. *Environmental DNA*. https://doi.org/10.1002/edn3.489
* Di Tommaso P et al. (2017) Nextflow enables reproducible computational workflows. *Nature Biotechnology* 35: 316–319.
* Gao X, Lin H, Revanna K, Dong Q (2017) A Bayesian taxonomic classification method for 16S rRNA gene sequences with improved species-level accuracy. *BMC Bioinformatics* 18: 247.
* Gordon A, Hannon GJ (2010) Fastx-toolkit. http://hannonlab.cshl.edu/fastx_toolkit/
* Kandlikar GS et al. (2018) ranacapa: An R package and Shiny web app to explore environmental DNA data with exploratory statistics and interactive visualizations. *F1000Research* 7: 1734.
* Langmead B, Salzberg SL (2012) Fast gapped-read alignment with Bowtie 2. *Nature Methods* 9: 357–359.
* Martin M (2011) Cutadapt removes adapter sequences from high-throughput sequencing reads. *EMBnet.journal* 17: 10–12.

# License

MIT; see [`license.txt`](license.txt).
