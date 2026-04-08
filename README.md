[![stability](https://img.shields.io/badge/Stability-stable-brightgreen.svg?style=flat-square)](https://gitlab.com/FLI_Bioinfo/nanobacta/-/releases)
[![License](https://img.shields.io/badge/License-BSD_3--Clause-blue.svg)](https://opensource.org/licenses/BSD-3-Clause)
[![Snakemake](https://img.shields.io/badge/Snakemake-%E2%89%A57.25.3-brightgreen.svg)](https://snakemake.github.io)
[![release](https://gitlab.com/FLI_bioinfo/nanobacta/-/badges/release.svg)](https://gitlab.com/FLI_Bioinfo/nanobacta/-/releases)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.14601976.svg)](https://doi.org/10.5281/zenodo.14601976)
[![OS](https://img.shields.io/badge/OS-Linux-brightgreen)]()

# Nanobacta<!-- omit from toc -->

**Nanobacta** is a Snakemake-based workflow for assembling bacterial genomes from Oxford Nanopore Technologies (ONT) sequencing data.
It supports both:

- **long-read-only assembly** from Nanopore data
- **hybrid assembly** from Nanopore + Illumina data

Nanobacta was used to evaluate the **intra-laboratory reproducibility of nanopore sequencing** in bacterial species.

## Citation<!-- omit from toc -->

If you use Nanobacta, please cite:

> Abdel-Glil, Mostafa Y., Christian Brandt, Mathias W. Pletz, Heinrich Neubauer and Lisa Sprague (2025).  
> **High intra-laboratory reproducibility of nanopore sequencing in bacterial species underscores advances in its accuracy.**  
> *Microbial Genomics*. DOI: [10.1099/mgen.0.001372](https://doi.org/10.1099/mgen.0.001372)

Please also cite the third-party software used by the workflow where appropriate; see [References](#references).

## Table of contents<!-- omit from toc -->

- [Overview](#overview)
- [Highlights](#highlights)
- [Assembly modes](#assembly-modes)
- [Installation](#installation)
  - [Recommended: Apptainer / Singularity image](#recommended-apptainer--singularity-image)
  - [Alternative: Conda installation](#alternative-conda-installation)
- [Quick start](#quick-start)
  - [Single sample Processing](#single-sample-processing)
    - [Long-read-only assembly](#long-read-only-assembly)
    - [Hybrid assembly](#hybrid-assembly)
  - [Multiple sample Processing](#multiple-sample-processing)
    - [Requirement of the input sample sheet](#requirement-of-the-input-sample-sheet)
- [Selected options](#selected-options)
  - [`--skip-check-sheet`](#--skip-check-sheet)
  - [`--conda-prefix PATH`](#--conda-prefix-path)
  - [`--snakemake-args "..."`](#--snakemake-args-)
  - [`-X`](#-x)
- [Full command-line help](#full-command-line-help)
- [Manuscript data](#manuscript-data)
- [Author](#author)
- [References](#references)
- [License](#license)

## Overview

![Nanobacta workflow](misc/wf.png)

## Highlights

- Supports **long-read-only** and **hybrid** bacterial genome assembly workflows
- Accepts **single-sample** input or **batch processing** through a sample sheet
- Supports sample sheets in **Excel**, **CSV**, and **TSV** format
- Includes optional read QC, polishing, genome reorientation, contamination filtering, and plasmid recovery
- Distributed as a **Singularity / Apptainer image** starting with **v0.3.0**
- Container image includes Nanobacta together with **prebuilt Conda environments** for easier deployment on Linux systems and HPC clusters

## Assembly modes

| Step | Long-read-only | Hybrid |
|---|---:|---:|
| Read QC (Porechop_abi, Filtlong, NanoQ) | ✅ | ✅ |
| Long-read assembly (Flye) | ✅ | ✅ |
| Genome reorientation (Dnaapler) | ✅ | ✅ |
| Long-read polishing (Racon / Medaka) | ✅ | ✅ |
| Short-read polishing (Fastp, Polypolish, Pypolca) | ❌ | ✅ |
| Assembly filtering and QC | ✅ | ✅ |
| Plasmid recovery (Plassembler) | ✅ | ✅ |

## Installation

### Recommended: Apptainer / Singularity image

Starting with **v0.3.0**, Nanobacta is available as a container image.
This is the recommended installation method because it simplifies deployment and avoids rebuilding workflow environments at runtime. The image ships with Nanobacta and prebuilt Conda environments.

```bash
IMAGE_DIR="/path/to/container_images"
mkdir -p "$IMAGE_DIR"

apptainer pull --dir "$IMAGE_DIR" \
  oras://registry.gitlab.com/fli_bioinfo/nanobacta:v0.3.0

NANOBACTA_IMAGE="$IMAGE_DIR/nanobacta_v0.3.0.sif"

# Check the installation
apptainer run "$NANOBACTA_IMAGE" --help
apptainer exec "$NANOBACTA_IMAGE" nanobacta --check_dep
```

**Notes on the container image**

- The image is **intentionally large** because the required Conda environments are created **inside the image**.
- This improves portability and makes execution more predictable on shared systems and HPC environments.
- The container entrypoint already runs `nanobacta`, so both of the following are valid:

```bash
apptainer run "$NANOBACTA_IMAGE" --help
apptainer exec "$NANOBACTA_IMAGE" nanobacta --help
```

**Optional shell helper**

To call `nanobacta` directly from your shell:

```bash
cat >> ~/.bashrc <<'EOSHELL'
export NANOBACTA_IMAGE="/full/path/to/nanobacta_v0.3.0.sif"

nanobacta() {
  apptainer exec "$NANOBACTA_IMAGE" nanobacta "$@"
}
EOSHELL

source ~/.bashrc
```

### Alternative: Conda installation

The following Snakemake versions were tested with Nanobacta:

- `7.28.2`
- `8.10.0`
- `8.25.3`

A tested installation example is shown below:

```bash
# Create and activate a Snakemake environment
conda create -n nanobacta_env -c conda-forge -c bioconda \
  snakemake==8.25.3 snakemake-wrapper-utils

conda activate nanobacta_env

# Clone Nanobacta
git clone https://gitlab.com/FLI_Bioinfo/nanobacta.git "$CONDA_PREFIX/opt/nanobacta"

# Optional: link the launcher into your PATH
ln -s "$CONDA_PREFIX/opt/nanobacta/bin/nanobacta" "$CONDA_PREFIX/bin/nanobacta"

# Check installation
nanobacta --help
```

## Quick start

### Single sample Processing 

#### Long-read-only assembly

```bash
nanobacta -l /path/to/sample.fastq.gz -o /path/to/results
```

#### Hybrid assembly

```bash
nanobacta -l /path/to/nanopore.fastq.gz -1 /path/to/illumina_R1.fastq.gz -2 /path/to/illumina_R2.fastq.gz -o /path/to/results
```

### Multiple sample Processing

For the processing of multiple samples, use sample sheet. A template sample sheet is included in this repository: [template_nanobacta.xlsx](template_nanobacta.xlsx)

```bash
nanobacta \
  -i /absolute/path/to/sample_table.xlsx \
  -f excel \
  -o /absolute/path/to/results
```

#### Requirement of the input sample sheet
  
 - Nanobacta accepts sample sheets in the following formats: `excel`, `csv`, `tsv`
 - The sample sheet must contain the following columns:

```text
sample,data_type,nanopore,illumina_read1,illumina_read2
```

  - Column definitions:

    1. `sample` — sample identifier
         - Sample names may contain alphanumeric characters with optional separators: `-`, `_`, `.`
         - Sample names must **not** be entirely numeric
    2. `data_type` — either `nanopore` or `hybrid`
         - A single sample sheet must contain **only one** `data_type`:
            - all `nanopore`, or
            - all `hybrid`
         - Do **not** mix `nanopore` and `hybrid` samples in the same input table
    3. `nanopore` — path to ONT FASTQ file - Must be **gzip-compressed** (`*.gz`)
    4. `illumina_read1` — path to Illumina R1 FASTQ file - Must be **gzip-compressed** (`*.gz`)
    5. `illumina_read2` — path to Illumina R2 FASTQ file - Must be **gzip-compressed** (`*.gz`)


 - Minimal examples:

```text
sample,data_type,nanopore,illumina_read1,illumina_read2
sample_01,nanopore,/path/to/sample_01.fastq.gz,,
```

```text
sample,data_type,nanopore,illumina_read1,illumina_read2
sample_02,hybrid,/path/to/sample_02.fastq.gz,/path/to/sample_02_R1.fastq.gz,/path/to/sample_02_R2.fastq.gz
```

## Selected options

Commonly useful options include:

| Option | What it controls | Typical use |
|---|---|---|
| `--skip-check-sheet` | Skip sample-sheet and input FASTQ/compression validation before workflow setup | Use only when the sheet has already been validated elsewhere |
| `--conda-prefix PATH` | Directory where Snakemake creates or reuses Conda environments | Important for native/local runs and shared HPC filesystems |
| `--snakemake-args "..."` | Extra arguments passed directly to Snakemake | Useful for cluster settings, reruns, latency handling, and resource tuning |
| `-X` | Configure the workflow but do not run Snakemake | Helpful for debugging or inspecting generated config/files |

### `--skip-check-sheet`

By default, Nanobacta validates the sample sheet and checks input files before launching the workflow. This helps catch common issues early, such as:
- missing files
- wrong compression or unsupported FASTQ naming
- malformed sample sheets
- invalid sample names
- incompatible sample-type combinations

This by-deafult initial validation of the sample sheet make take some time especially when processing many samples. This is also unnecessary when rerunning the pipeline on an already validated sample sheet .  

`--skip-check-sheet` disables those pre-run checks.


### `--conda-prefix PATH`

This option matters only if ``Nanobacta`` has been installed with Conda. - **You do not need to set it inside the Singularity/Apptainer image**, because the container wrapper already runs Nanobacta with an in-image Conda prefix at `/opt/nanobacta_envs`. 

For conda installation, this flag explicitly tells Snakemake where to store the Conda environments used by the workflow.

- On a normal local or HPC installation, Snakemake may create many environments the first time the workflow runs.
- Storing them in a fixed location allows them to be reused across runs instead of being recreated repeatedly.
- On shared systems, choosing a location with enough space can prevent failures caused by quota or temporary-directory limits.

Example:

```bash
nanobacta   -l reads.fastq.gz   -o results   --conda-prefix /scratch/$USER/nanobacta_envs
```

### `--snakemake-args "..."`

Use this option to pass additional arguments directly to Snakemake without changing Nanobacta itself.

This is mainly useful when you need to:
- adjust scheduler or filesystem behavior
- rerun incomplete or outdated jobs
- tune execution on clusters or network filesystems
- add advanced Snakemake flags that Nanobacta does not expose directly

Common examples:

```bash
# Wait longer for files to appear on slower filesystems
nanobacta   -i sample_table.csv -f csv -o results   --snakemake-args "--latency-wait 60"
```

```bash
# Rerun incomplete jobs and use mtime-based triggers
nanobacta   -i sample_table.csv -f csv -o results   --snakemake-args "--rerun-incomplete --rerun-triggers mtime"
```

```bash
# Example for cluster or profile-based execution
nanobacta   -i sample_table.csv -f csv -o results   --snakemake-args "--profile myprofile"
```

Tip: put the full Snakemake argument string in quotes so it is passed through correctly as a single value.

### `-X`

Use `-X` to generate the workflow configuration without starting Snakemake. This is useful for checking generated files, confirming parameter interpretation, or debugging sample-sheet handling before a full run.

Example:

```bash
nanobacta \
  -i /absolute/path/to/sample_table.csv \
  -f csv \
  -o /absolute/path/to/results \
  --snakemake-args "--rerun-triggers mtime --latency-wait 60"
```

## Full command-line help

```text
Nanobacta: Assemble Oxford Nanopore sequencing data of bacterial genomes
------------------------------------------------------------------------------
Version    : 0.3.0 - 21-03-2026
Author     : Mostafa Abdel-Glil <mostafa.abdelglil@fli.de>
Source code: https://gitlab.com/FLI_Bioinfo/nanobacta
------------------------------------------------------------------------------
USAGE:
   nanobacta -l <long_reads> -o <working_dir>                                    # One sample - nanopore only
   nanobacta -l <long_reads> -1 <illumina_r1> -2 <illumina_r2> -o <working_dir>  # One sample - nanopore + short reads
   nanobacta -i <sample_table.xlsx> -f excel -o <working_dir>                    # Multiple samples
------------------------------------------------------------------------------
INPUT:
   SINGLE SAMPLE
   -l,  --long_reads XXX        Nanopore reads in fastq format - must be gz compressed
   -1,  --illumina_r1 XXX       Forward Illumina reads - must be gz compressed
   -2,  --illumina_r2 XXX       Reverse Illumina reads - must be gz compressed
   -n,  --name XXX              Sample name. Default: sample
   MULTIPLE SAMPLES
   -i, --input_table XXX        FILE specifies samples, data types and paths to fastq files
                                Pattern: sample,data_type,nanopore,illumina_read1,illumina_read2
   -f, --table_format XXX       Format of sample table '-i'. Select between {excel,csv,tsv}
   --skip-check-sheet           Skip validation of the sample sheet and FASTQ/compression checks
OUTPUT:
   -o, --output-directory XXX   Working directory (default: Nanobacta_results_[time stamp]/)
   -w, --overwrite              Overwrite existing directory. Useful to append results to previous runs
WORKFLOW:
   MODULES
   --read_qc BOOL               [True|False] QC nanopore reads with filtlong, porechop and nanoq. (Default: True)
   --long_read_polish BOOL      [True|False] Polish assemblies with long reads. (Default: True)
   --short_read_polish BOOL     [True|False] Polish assemblies with short reads. (Default: True)
   --rotate_genome BOOL         [True|False] Use dnaapler to reorient circularized contigs. (Default: True)
   --assemble_plasmids BOOL     [True|False] Assemble plasmids with Plassembler. (Default: True)
SETTINGS:
   READ QC
   --use_porechop BOOL          [True|False] Use Porechop_abi for adapter trimming. (Default: True)
   --subsample_w_rasusa BOOL    [True|False] Use rasusa for read subsampling. (Default: False)
   --use_filtlong BOOL          [True|False] Use Filtlong for read filtering. (Default: True)
   --porechop_args XXX          Arguments to be passed to porechop_abi. (Default: <empty>)
   --rasusa_args XXX            Rasusa arguments. (Default: -c 100 -g 5MB -O g)
   --filtlong_args XXX          Filtlong arguments. (Default: --min_mean_q 10 -t 400000000 --min_length 1000 -p 95)
   ASSEMBLY
   --flye_args XXX              Arguments to be passed to Flye. (Default: -i 3)
   POLISHING
   --use_racon BOOL             [True|False] Polish assemblies with racon. (Default: False)
   --racon_iteration N          Number of polishing iterations with Racon. (Default: 2)
   --medaka_model XXX           Medaka model. Default: r1041_e82_400bps_bacterial_methylation
   --use_polypolish BOOL        [True|False] Polish assemblies with Polypolish. (Default: True)
   --polypolish_iteration N     Number of polishing iterations with Polypolish. (Default: 1)
   --pypolca_args XXX           Arguments to be passed to Pypolca. (Default: <empty>)
   ASSEMBLY Filtering + QC
   --clean_assemblies BOOL      [True|False] Filter out DCS sequences. (Default: True)
   --min_cov N                  Coverage cutoff. Discard contigs below this value. (Default: 5)
   --min_len N                  Length cutoff. Discard contigs below this value. (Default: 0)
   --use_qualimap BOOL          [True|False] QC assembly with qualimap. (Default: False)
   --qualimap_args XXX          Arguments to be passed to Qualimap. (Default: --java-mem-size=5G)
   PLASMID ASSEMBLY
   --plassembler_db XXX         Plassembler database. (Default: )
   --plassembler_args XXX       Arguments to be passed to Plassembler. (Default: <empty>)
EXECUTION:
   -X, --do_not_run             Do not execute snakemake workflow after configuration
   -t, --threads N              Number of threads to use when executing the workflow (default: 256)
   --conda-prefix XX            Directory to store conda envs (default: nanobacta/condaenvs)
   --snakemake-args XXX         Add Extra Snakemake arguments. Quote the values
GENERAL:
   -h, --help                   Show this help message and exit
   --check_dep                  Check if dependencies are installed and correctly configured, then exit
   --quiet                      Suppress wrapper messages. Report only warnings, errors and workflow output
   --version                    Show nanobacta version number and exit
```

## Manuscript data

Nanobacta (version 0.2.0) was applied to evaluate the intra-laboratory reproducibility of nanopore sequencing in different bacterial species.
Accession numbers for raw sequencing data and generated assemblies are available here:

- [manuscript.md](manuscript.md)

## Author

- Mostafa Abdel-Glil ([@mostafaabdelglil](https://gitlab.com/mostafaabdelglil))

## References

- porechop_abi (https://github.com/bonsai-team/Porechop_ABI)
- filtlong (https://github.com/rrwick/Filtlong)
- rasusa (https://github.com/mbhall88/rasusa)
- flye (https://github.com/mikolmogorov/Flye)
- racon (https://github.com/isovic/racon)
- medaka (https://github.com/nanoporetech/medaka)
- polypolish (https://github.com/rrwick/Polypolish)
- fastp (https://github.com/OpenGene/fastp)
- pypolca (https://github.com/gbouras13/pypolca)
- Dnaapler (https://github.com/gbouras13/dnaapler)
- plassembler (https://github.com/gbouras13/plassembler)
- seqkit (https://bioinf.shenwei.me/seqkit/)
- qualimap (https://github.com/EagleGenomics-cookbooks/QualiMap)
- bam2cov (https://telatin.github.io/bamtocov/)
- snakemake (https://snakemake.readthedocs.io/en/stable/)

## License

[BSD 3-Clause License](https://opensource.org/license/bsd-3-clause/)  
Copyright © 2022-present Mostafa Abdel-Glil
