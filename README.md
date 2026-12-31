[![stability](https://img.shields.io/badge/Stability-stable-brightgreen.svg?style=flat-square)](https://github.com/magbio/nanobacta/releases)
[![License](https://img.shields.io/badge/License-BSD_3--Clause-blue.svg)](https://opensource.org/licenses/BSD-3-Clause)
[![Snakemake](https://img.shields.io/badge/Snakemake-%E2%89%A57.32.4-brightgreen.svg)](https://snakemake.github.io)
[![release](https://img.shields.io/github/v/release/magbio/nanobacta)](https://github.com/magbio/nanobacta/releases)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.14601976.svg)](https://doi.org/10.5281/zenodo.14601976)
[![OS](https://img.shields.io/badge/OS-Linux-brightgreen)]()

# Nanobacta<!-- omit from toc -->

**Nanobacta** is a Snakemake workflow that assembles bacterial genomes from Oxford Nanopore Technologies (ONT) sequencing data. It supports:

- **long-read-only assembly** from Nanopore reads
- **hybrid assembly** from Nanopore and Illumina reads

It takes one sample or a sample sheet, and runs read preparation, assembly, reorientation, polishing, contig filtering and quality control. Plasmid assembly is optional.

Nanobacta was used to evaluate the **intra-laboratory reproducibility of nanopore sequencing** in bacterial species.

## Citation<!-- omit from toc -->

> Abdel-Glil, Mostafa Y., Christian Brandt, Mathias W. Pletz, Heinrich Neubauer and Lisa Sprague (2025).  
> **High intra-laboratory reproducibility of nanopore sequencing in bacterial species underscores advances in its accuracy.**  
> *Microbial Genomics*. DOI: [10.1099/mgen.0.001372](https://doi.org/10.1099/mgen.0.001372)

Please also cite the tools that the workflow runs, see [References](#references).

## Table of contents<!-- omit from toc -->

- [Workflow](#workflow)
- [Installation](#installation)
- [Quick start](#quick-start)
- [Sample sheet](#sample-sheet)
- [Settings file](#settings-file)
- [Results](#results)
- [Changing the defaults](#changing-the-defaults)
- [Selected options](#selected-options)
- [Running Snakemake directly](#running-snakemake-directly)
- [Full command-line help](#full-command-line-help)
- [Testing](#testing)
- [Manuscript data](#manuscript-data)
- [Author](#author)
- [References](#references)
- [License](#license)

## Workflow

![Nanobacta workflow](misc/wf.png)

### Steps<!-- omit from toc -->

1. **Read preparation.** NanoQ reports statistics of the raw reads. Filtlong removes short and low-quality reads and keeps the best reads up to 100× the genome size. Porechop_ABI then trims the adapters. Rasusa can randomly subsample the reads before Filtlong (off by default).
2. **Assembly.** Flye assembles the long reads with its default settings for high-quality Nanopore reads (`--nano-hq`).
3. **Reorientation.** Dnaapler rotates circular contigs so that they start with *dnaA* or *repA*. Contigs that Flye did not circularize stay as they are.
4. **Long-read polishing.** Medaka polishes the assembly.
5. **Short-read polishing** (hybrid only). fastp trims the Illumina reads, then Polypolish and Pypolca polish the assembly.
6. **Assembly filter.** Contigs that consist of the ONT control strand (DCS) to at least half of their length are removed (`--clean_assemblies`, on by default). Contigs with a mean read coverage below `--min_cov` (default 5) or shorter than `--min_len` (default 0) are always removed, also with `--clean_assemblies false`.
7. **Plasmids** (off by default). Plassembler assembles plasmids separately, because long-read assemblers can miss small ones. It uses the raw Nanopore reads, randomly subsampled to about 100×. Filtlong prefers long reads and could remove the reads of small plasmids.

### Genome size and read depth<!-- omit from toc -->

Nanobacta needs the genome size to select reads up to 100× depth. The size of each sample is taken from the first of these sources that gives one:

1. the column `genome_size` of the [sample sheet](#sample-sheet)
2. the option `--genome_size`, for example `--genome_size 5m`, `4.8m` or `5000000`
3. an estimate with LRGE, from the overlaps between the raw reads of the sample

The size that was used is saved in `2_results_per_sample/<sample>/1_quality_ont_reads/genome_size.txt`. Samples with less than 100× depth keep all reads that pass the quality filters.

### Rules<!-- omit from toc -->

The Snakemake rules of a hybrid sample with plasmid assembly and Qualimap, drawn with [Snakevision](https://github.com/OpenOmics/snakevision):

<a href="misc/snakevision.svg"><img src="misc/snakevision.png" alt="Rules of the workflow and their connections" width="500"></a>

## Installation

### Recommended: Apptainer / Singularity image<!-- omit from toc -->

The image contains Nanobacta, all tools and the default Medaka model. Nothing is installed when it runs. It is large (about 2.5 GB) for this reason.

```bash
IMAGE_DIR="/path/to/container_images"
mkdir -p "$IMAGE_DIR"

apptainer pull --dir "$IMAGE_DIR" \
  oras://ghcr.io/magbio/nanobacta:v0.4.0

NANOBACTA_IMAGE="$IMAGE_DIR/nanobacta_v0.4.0.sif"

# Check the installation
apptainer run "$NANOBACTA_IMAGE" --check_dep
apptainer run "$NANOBACTA_IMAGE" --help
```

Apptainer usually shows only your home folder, the current folder and `/tmp` to the programs in the image. Add the folders of your reads and results with `--bind`:

```bash
apptainer run --bind /data "$NANOBACTA_IMAGE" -l /data/reads/sample.fastq.gz -o /data/results/sample
```

To call `nanobacta` directly from your shell:

```bash
cat >> ~/.bashrc <<'EOSHELL'
export NANOBACTA_IMAGE="/full/path/to/nanobacta_v0.4.0.sif"

nanobacta() {
  apptainer run "$NANOBACTA_IMAGE" "$@"
}
EOSHELL

source ~/.bashrc
```

### Pixi<!-- omit from toc -->

[Pixi](https://pixi.sh) installs the versions that are recorded in [pixi.lock](pixi.lock), on x86-64 Linux. Conda is included.

```bash
git clone https://github.com/magbio/nanobacta.git
cd nanobacta
pixi install --locked

# Check the installation
pixi run nanobacta --check_dep

# Run Nanobacta from the repository
pixi run nanobacta -l /path/to/nanopore.fastq.gz -o /path/to/results
```

From any other folder, give the path of the repository. Relative paths then start from your current folder:

```bash
pixi run --manifest-path /path/to/nanobacta nanobacta -l nanopore.fastq.gz -o results
```

`pixi shell --manifest-path /path/to/nanobacta` opens a shell in which `nanobacta` works directly.

### Conda<!-- omit from toc -->

This needs Conda, for example from [Miniforge](https://conda-forge.org/download/), on x86-64 Linux.

```bash
git clone https://github.com/magbio/nanobacta.git
cd nanobacta

# Create and activate the environment
conda env create -f environment.yaml
conda activate nanobacta

# Optional: link the command into the environment
ln -s "$PWD/bin/nanobacta" "$CONDA_PREFIX/bin/nanobacta"

# Check the installation
nanobacta --check_dep
```

**Updating from 0.3.0:** csvtk is no longer part of the repository. It is only needed for sample sheets in Excel format: `conda install -c conda-forge -c bioconda csvtk`. The [changelog](CHANGELOG.md) lists all changes, including those that affect the results.

**First run with Pixi or Conda:** Snakemake installs the assembly tools from the files in [workflow/envs](workflow/envs), and the default Medaka model is downloaded. This can take several minutes and needs internet access.

Both installations use Snakemake 9.27.2. Nanobacta was also tested with Snakemake 8.25.3 and 7.32.4. Snakemake 7 needs `mamba`, or `--conda-frontend conda` in `--snakemake-args`.

## Quick start

One sample, Nanopore reads only:

```bash
nanobacta -l /path/to/nanopore.fastq.gz -n sample_01 -o /path/to/results
```

One sample, Nanopore and Illumina reads:

```bash
nanobacta -l /path/to/nanopore.fastq.gz -1 /path/to/illumina_R1.fastq.gz -2 /path/to/illumina_R2.fastq.gz \
  -n sample_01 -o /path/to/results
```

Several samples:

```bash
nanobacta -i /path/to/sample_sheet.xlsx -o /path/to/results
```

All settings from a file:

```bash
nanobacta --config-file settings.yaml
```

The reads must be FASTQ files. They can be compressed with gzip (`.gz`) or uncompressed. The paths of the reads and of the output folder must not contain spaces, because Flye does not accept them.

To continue an interrupted run, repeat the command with `-w`. Finished steps are not repeated.

## Sample sheet

The sheet can be an Excel (`.xlsx`), CSV or TSV file. The format is detected. The needed columns depend on `data_type`:

| Column | Content | `nanopore` | `hybrid` |
|---|---|:---:|:---:|
| `sample` | Name of the sample, different for each row | ✅ | ✅ |
| `data_type` | `nanopore` or `hybrid`, the same for all rows | ✅ | ✅ |
| `nanopore` | Path of the Nanopore reads | ✅ | ✅ |
| `illumina_read1` | Path of the forward Illumina reads | – | ✅ |
| `illumina_read2` | Path of the reverse Illumina reads | – | ✅ |
| `genome_size` | Number of bases, for example `5000000` or `5m`. Estimated if empty | optional | optional |

Nanopore samples:

```text
sample,data_type,nanopore
sample_01,nanopore,/path/to/sample_01.fastq.gz
sample_02,nanopore,reads/sample_02.fastq
```

Hybrid samples, here with a genome size for the first sample only:

```text
sample,data_type,nanopore,illumina_read1,illumina_read2,genome_size
sample_03,hybrid,sample_03.fastq.gz,sample_03_R1.fastq.gz,sample_03_R2.fastq.gz,5m
sample_04,hybrid,sample_04.fastq.gz,sample_04_R1.fastq.gz,sample_04_R2.fastq.gz,
```

- Sample names consist of letters and digits, with single `-`, `_` or `.` between them. They must not consist of digits only. Spaces are replaced by `_`.
- Relative paths are searched from the current folder, and then from the folder of the sheet. Nanobacta writes the full paths to the sheet in the output folder.
- Use separate sheets and runs for `nanopore` and `hybrid` samples.
- The order of the columns, capital letters, empty rows and additional columns do not matter. CSV files may use commas or semicolons.
- In Excel files, the sheet named `Sample_sheet` is read, or the first one if this name does not exist. [template_nanobacta.xlsx](template_nanobacta.xlsx) is a template. Replace its two example rows.

Before the run, Nanobacta checks the sheet and the start of each read file:

- The files exist, are in FASTQ format, and their names fit their content (`.gz` only for compressed files).
- The Nanopore column contains no Illumina reads, and the Illumina columns contain no long reads.
- `illumina_read1` and `illumina_read2` are different files. A warning is shown if they start with different read names, or if several samples use the same file.

This takes about a second for several hundred files. It does not find files that are damaged further on, for example after an interrupted download. The first step that reads the complete file then stops with an error.

If there are problems, Nanobacta stops before the run and lists all of them, together with the columns that it found and what is needed:

```text
Error: The sample sheet cannot be used: samples.csv

Problems:
  - The column 'illumina_read2' is missing, but hybrid samples need it
  - Line 3, sample 'sample_04', nanopore: the file does not exist: /path/to/sample_04.fastq.gz

Columns found: [sample] [data_type] [nanopore] [illumina_read1]
```

## Settings file

`--config-file` reads the samples and all other settings from a YAML file:

```yaml
samples: samples.csv
working_dir: results
genome_size: 5000000
assemble_plasmids: true
plassembler_db: /path/to/plassembler_db
length_cutoff: 1000
threads: 16
```

```bash
nanobacta --config-file settings.yaml
```

- [config/config.yaml](config/config.yaml) contains all settings with their default values, and [config/README.md](config/README.md) describes them. Settings that are left out keep their default.
- Options on the command line replace the values of the file. For example, `nanobacta --config-file settings.yaml --min_len 500` uses 500 instead of 1000.
- Relative paths of `samples` and `plassembler_db` are searched from the current folder, and then from the folder of the settings file. `working_dir` starts from the current folder.
- The file is checked with a [schema](workflow/schemas/config.schema.yaml) before the run. Unknown names and wrong values are listed together.
- The `config.yaml` in the output folder of a run can be used again in this way.

## Results

The main results of all samples are in `3_results_all_samples/`. Most users only need this folder:

```text
results/
├── 3_results_all_samples/
│   ├── 0_final_assembly/<sample>.fasta   Final assembly of each sample
│   ├── assemblies_stats.tsv              Assembly statistics, one row per sample
│   ├── coverage_per_contig.tsv           Contigs of the final assemblies, one row per contig
│   ├── ont_reads_stats.tsv               Statistics of the raw Nanopore reads, one row per sample
│   ├── plasmids/<sample>_plasmids.fasta  Plasmids from Plassembler (optional)
│   ├── plasmid_summary.tsv               Table of these plasmids (optional)
│   ├── coverage_qualimap.pdf             Qualimap comparison of the samples (optional)
│   └── versions/                         Versions of the tools, and the Medaka model
├── 2_results_per_sample/<sample>/        Files of each step, with their logs
├── 1_input_samples/                      Sample sheet of the run, with full paths
├── config.yaml                           Settings of the run
└── <time>_nanobacta.log                  Messages of the nanobacta command
```

The first three tables are also saved as Excel files (`.xlsx`).

### Assembly statistics: `assemblies_stats.tsv`<!-- omit from toc -->

| Column | Meaning |
|---|---|
| `sample` | Sample name |
| `num_seqs` | Number of contigs. A complete genome has one contig for each chromosome and plasmid |
| `sum_len` | Total length of the assembly in bp |
| `min_len`, `avg_len`, `max_len` | Length of the shortest contig, mean length, and length of the longest contig |
| `sum_gap` | Number of gap characters in the sequences |
| `N50` | Contigs of at least this length contain half of the assembly |
| `GC(%)` | GC content |
| `mean_coverage` | Mean read depth over all contigs before the assembly filter |

### Contigs: `coverage_per_contig.tsv`<!-- omit from toc -->

| Column | Meaning |
|---|---|
| `sample`, `contig_nr` | Sample name, and name of the contig in the FASTA file |
| `mean_coverage` | Mean read depth of the contig. A plasmid with several copies per cell has a higher depth than the chromosome |
| `length`, `GC` | Length in bp and GC content in % |
| `circ.` | `Y` if Flye assembled the contig as a circle, otherwise `N` |

The read depth in both tables comes from the Nanopore reads that were used for the assembly. It is therefore usually close to 100× or lower, even if the sample was sequenced more deeply.

### Nanopore reads: `ont_reads_stats.tsv`<!-- omit from toc -->

Number of reads and bases, read N50, longest and shortest read, and mean and median of read length and quality. The values describe the raw reads, before filtering.

### Optional results<!-- omit from toc -->

- **Plasmids** (`--assemble_plasmids true`): the plasmids from Plassembler are separate files and are not added to the final assembly. The final assembly can contain the same plasmids, if Flye also assembled them. Samples without plasmids have an empty FASTA file and no row in `plasmid_summary.tsv`. If no sample has plasmids, the table is empty.
- **Qualimap** (`--use_qualimap true`): the report of each sample is in `2_results_per_sample/<sample>/4_quality_ont_assembly/qualimap/`. The comparison `coverage_qualimap.pdf` needs at least two samples.

### Files of each step: `2_results_per_sample/<sample>/`<!-- omit from toc -->

The folders are listed in the order of the steps, which differs from their numbers:

| Folder | Main files |
|---|---|
| `1_quality_ont_reads/` | `trimmed.fastq.gz`: reads that were used for the assembly<br>`genome_size.txt`: genome size that was used to select them<br>`fastp.html`: report of the Illumina reads (hybrid only) |
| `2_flye_assembly_ont/` | `flye_assembly.fasta`: assembly before polishing<br>`assembly_graph.gfa`: assembly graph, for example for Bandage<br>`assembly_info.txt`: contig table of Flye |
| `4_genome_rotation/` | `<sample>.fasta`: assembly after Dnaapler<br>`<sample>.reorientation_summary.tsv`: gene and position of the new start |
| `3_polished_assembly/` | `assembly_medaka.fasta`, and for hybrid samples `assembly_polypolish.fasta` and `assembly_pypolca.fasta`: assembly after each polisher |
| `4_quality_ont_assembly/` | Read depth of the sample |
| `4_genome_clean/` | `<sample>_dcs.fasta`: contigs that were removed as control strand (DCS)<br>`<sample>_highcov.fasta`: assembly after all filters |
| `plasmids/` | Complete output of Plassembler (optional) |

If a step fails, its log file (`.log`) in these folders shows the reason. The reads after Rasusa and Filtlong are deleted when they are no longer needed. If adapter trimming is switched off, the output of the last read step is kept instead of `trimmed.fastq.gz`.

## Changing the defaults

| Aim | Options |
|---|---|
| Use a known genome size | `--genome_size 5m` |
| Keep a fixed number of bases, here 500 Mb, instead of 100× | `--filtlong_args "--min_mean_q 10 --min_length 1000 -p 95 -t 500000000"` |
| Use all raw reads without filtering and trimming | `--read_qc false` |
| Give Flye additional arguments, here three polishing rounds | `--flye_args "-i 3"` |
| Skip the polishing with Medaka | `--long_read_polish false` |
| Use the Medaka model for other basecalling settings | `--medaka_model <name or file>` |
| Assemble plasmids | `--assemble_plasmids true --plassembler_db /path/to/plassembler_db` |
| Give Plassembler more reads, here 200× | `--rasusa_args "-c 200 -s 1"` |
| Keep contigs of the control strand (DCS) | `--clean_assemblies false` |
| Keep all contigs | `--clean_assemblies false --min_cov 0` |
| Remove contigs shorter than 1000 bp | `--min_len 1000` |

The value of an `--..._args` option replaces the default arguments of this tool, so repeat those that you want to keep.

Without `--plassembler_db`, the Plassembler database is downloaded for each run. [config/README.md](config/README.md#plasmids) shows how to download it once.

## Selected options

### `--skip-check-sheet`<!-- omit from toc -->

Does not open the read files before the run. This can save time on slow network storage, if the same sheet was already checked. The columns, sample names, data types and genome sizes are always checked.

### `--conda-prefix PATH`<!-- omit from toc -->

The folder in which Snakemake installs the tools. The default is `condaenvs/` in the Nanobacta folder.

- The tools are installed once and reused by all runs that use the same folder.
- On shared systems, choose a folder with enough space.
- Nanobacta remembers the folder in `~/.config/nanobacta/config` and uses it for the next runs.

This option is not needed with the Apptainer image, which contains the tools in `/opt/nanobacta_envs`.

Example:

```bash
nanobacta -l reads.fastq.gz -o results --conda-prefix /scratch/$USER/nanobacta_envs
```

### `--snakemake-args "..."`<!-- omit from toc -->

Arguments for Snakemake, in quotes. They **replace** the default arguments `-k --ri --rerun-triggers mtime -p`, so repeat those that you want to keep:

| Default argument | Effect |
|---|---|
| `-k` | Continue with the other samples if one fails |
| `--ri` | Repeat steps that were interrupted |
| `--rerun-triggers mtime` | Repeat a finished step only if its input files are newer |
| `-p` | Show the commands |

```bash
# Wait longer for files on slow network storage
nanobacta -i sample_sheet.csv -o results \
  --snakemake-args "-k --ri --rerun-triggers mtime -p --latency-wait 60"

# Use a Snakemake profile, for example for a cluster
nanobacta -i sample_sheet.csv -o results --snakemake-args "--profile myprofile"
```

### `-X`<!-- omit from toc -->

Writes the configuration and shows the planned steps without starting the analysis. Nanobacta then prints the Snakemake command that starts it. Without `-X`, the analysis starts directly.

```bash
nanobacta -i sample_sheet.csv -o results -X
```

## Running Snakemake directly

The workflow also runs without the `nanobacta` command. Copy the folder [config](config) to your working folder, edit `config/config.yaml` and `config/samples.csv`, and start Snakemake there:

```bash
snakemake -s /path/to/nanobacta/workflow/Snakefile --cores 16 --use-conda
```

The settings are described in [config/README.md](config/README.md).

## Full command-line help

```text
Nanobacta: Assemble Oxford Nanopore sequencing data of bacterial genomes
------------------------------------------------------------------------------
Version    : 0.4.0
Author     : Mostafa Abdel-Glil <mostafa.abdelglil@fli.de>
Source code: https://github.com/magbio/nanobacta
------------------------------------------------------------------------------
USAGE:
   nanobacta -l <long_reads> -o <working_dir>                                    # One sample - nanopore only
   nanobacta -l <long_reads> -1 <illumina_r1> -2 <illumina_r2> -o <working_dir>  # One sample - nanopore + short reads
   nanobacta -i <sample_table.xlsx> -o <working_dir>                             # Multiple samples
   nanobacta --config-file <config.yaml>                                         # All settings from a file
------------------------------------------------------------------------------
INPUT:
   SINGLE SAMPLE
   -l,  --long_reads XXX        Nanopore reads in FASTQ format, compressed with gzip or not
   -1,  --illumina_r1 XXX       Forward Illumina reads, compressed with gzip or not
   -2,  --illumina_r2 XXX       Reverse Illumina reads, compressed with gzip or not
   -n,  --name XXX              Sample name. Default: sample
   MULTIPLE SAMPLES
   -i, --input_table XXX        FILE specifies samples, data types and paths to fastq files
                                Columns for nanopore samples: sample,data_type,nanopore
                                Columns for hybrid samples  : sample,data_type,nanopore,illumina_read1,illumina_read2
                                Optional column             : genome_size (estimated if empty)
                                The format (Excel, CSV or TSV) is detected. '-f' of earlier versions is ignored
   --skip-check-sheet           Do not open the FASTQ files to check them before the run
   SETTINGS FILE
   --config-file XXX            YAML file with the samples and any other settings, see config/config.yaml
                                Options on the command line replace the values of the file
OUTPUT:
   -o, --output-directory XXX   Working directory (default: Nanobacta_results_[time stamp]/)
   -w, --overwrite              Overwrite existing directory. Useful to append results to previous runs
WORKFLOW:
   MODULES
   --read_qc BOOL               [True|False] QC nanopore reads with nanoq, filtlong and porechop. (Default: True)
   --long_read_polish BOOL      [True|False] Polish assemblies with long reads (Medaka). (Default: True)
   --short_read_polish BOOL     [True|False] Polish assemblies with short reads (Polypolish, Pypolca). (Default: True)
   --rotate_genome BOOL         [True|False] Use dnaapler to reorient circularized contigs. (Default: True)
   --assemble_plasmids BOOL     [True|False] Assemble plasmids with Plassembler. (Default: False)
SETTINGS:
   READ QC
   --genome_size N              Genome size of samples without a genome_size in the table, for example 5m. (Default: estimate it with LRGE)
   --subsample_w_rasusa BOOL    [True|False] Use rasusa for random subsampling before Filtlong. (Default: False)
   --use_filtlong BOOL          [True|False] Use Filtlong to keep the best reads, up to 100x the genome size. (Default: True)
   --use_porechop BOOL          [True|False] Use Porechop_abi for adapter trimming after Filtlong. (Default: True)
   --rasusa_args XXX            Rasusa arguments, also used to select the reads for Plassembler. (Default: -c 100 -s 1)
   --filtlong_args XXX          Filtlong arguments. Add '-t N' to keep N bases instead of 100x. (Default: --min_mean_q 10 --min_length 1000 -p 95)
   --porechop_args XXX          Arguments to be passed to porechop_abi. (Default: <empty>)
   ASSEMBLY
   --flye_args XXX              Arguments to be passed to Flye. (Default: <empty>)
   POLISHING
   --medaka_model XXX           Medaka model. Default: r1041_e82_400bps_bacterial_methylation
   --use_polypolish BOOL        [True|False] Polish assemblies with Polypolish. (Default: True)
   --polypolish_iteration N     Number of polishing iterations with Polypolish. (Default: 1)
   --pypolca_args XXX           Arguments to be passed to Pypolca. (Default: <empty>)
   ASSEMBLY Filtering + QC
   --clean_assemblies BOOL      [True|False] Remove contigs of the ONT control strand (DCS). (Default: True)
   --min_cov N                  Coverage cutoff. Discard contigs below this value, 0 keeps all. (Default: 5)
   --min_len N                  Length cutoff. Discard contigs below this value, 0 keeps all. (Default: 0)
   --use_qualimap BOOL          [True|False] QC assembly with qualimap. (Default: False)
   --qualimap_args XXX          Arguments to be passed to Qualimap. (Default: --java-mem-size=5G)
   PLASMID ASSEMBLY
   --plassembler_db XXX         Plassembler database. (Default: download for each run)
   --plassembler_args XXX       Arguments to be passed to Plassembler. (Default: <empty>)
EXECUTION:
   -X, --do_not_run             Do not execute snakemake workflow after configuration
   -t, --threads N              Number of threads to use when executing the workflow (default: all available)
   --conda-prefix XX            Directory to store conda envs (default: condaenvs/ in the Nanobacta folder)
   --snakemake-args XXX         Snakemake arguments, in quotes. Replaces the default: '-k --ri --rerun-triggers mtime -p'
GENERAL:
   -h, --help                   Show this help message and exit
   --check_dep                  Check if dependencies are installed and correctly configured, then exit
   --quiet                      Suppress wrapper messages. Report only warnings, errors and workflow output
   --version                    Show nanobacta version number and exit
```

## Testing

A small simulated test case and unit tests are described in [TESTING.md](TESTING.md).

## Manuscript data

Nanobacta (version 0.2.0) was applied to evaluate the intra-laboratory reproducibility of nanopore sequencing in different bacterial species.
Accession numbers for raw sequencing data and generated assemblies are available here:

- [manuscript.md](manuscript.md)

## Author

- Mostafa Abdel-Glil ([@magbio](https://github.com/magbio))

## References

- nanoq (https://github.com/esteinig/nanoq)
- lrge (https://github.com/mbhall88/lrge)
- rasusa (https://github.com/mbhall88/rasusa)
- filtlong (https://github.com/rrwick/Filtlong)
- porechop_abi (https://github.com/bonsai-team/Porechop_ABI)
- flye (https://github.com/mikolmogorov/Flye)
- Dnaapler (https://github.com/gbouras13/dnaapler)
- medaka (https://github.com/nanoporetech/medaka)
- fastp (https://github.com/OpenGene/fastp)
- bwa (https://github.com/lh3/bwa)
- polypolish (https://github.com/rrwick/Polypolish)
- pypolca (https://github.com/gbouras13/pypolca)
- plassembler (https://github.com/gbouras13/plassembler)
- minimap2 (https://github.com/lh3/minimap2)
- samtools (https://github.com/samtools/samtools)
- BamToCov (https://telatin.github.io/bamtocov/)
- qualimap (http://qualimap.conesalab.org/)
- seqkit (https://bioinf.shenwei.me/seqkit/)
- csvtk (https://github.com/shenwei356/csvtk)
- snakemake (https://snakemake.readthedocs.io/en/stable/)
- snakevision (https://github.com/OpenOmics/snakevision)

## License

[BSD 3-Clause License](https://opensource.org/license/bsd-3-clause/)  
Copyright © 2022-present Mostafa Abdel-Glil
