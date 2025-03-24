[![stablity](https://img.shields.io/badge/Stability-stable-brightgreen.svg?style=flat-square)](https://gitlab.com/FLI_Bioinfo/nanobacta/-/releases) 
[![License](https://img.shields.io/badge/License-BSD_3--Clause-blue.svg)](https://opensource.org/licenses/BSD-3-Clause) 
[![Snakemake](https://img.shields.io/badge/Snakemake-≥7.25.3-brightgreen.svg)](https://snakemake.github.io)
[![release](https://gitlab.com/FLI_bioinfo/nanobacta/-/badges/release.svg)](https://gitlab.com/FLI_Bioinfo/nanobacta/-/releases)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.14601976.svg )](https://doi.org/10.5281/zenodo.14601976 )
[![os](https://img.shields.io/badge/OS-Linux-brightgreen)]()

# `Nanobacta` - Assemble Oxford Nanopore sequencing data of bacterial genomes<!-- omit from toc -->

``nanobacta`` is a tool designed for assembling bacterial genomes from Oxford Nanopore sequencing data. It provides a  workflow for both approches: **long-read-only assemblies** and **hybrid assemblies (short and long reads)**.

This assembly workflow was used to **evaluate reproducibility of nanopore sequencing**.

## Citation <!-- omit from toc -->

Abdel-Glil, Mostafa Y., Christian Brandt, Mathias W. Pletz, Heinrich Neubauer and Lisa Sprague (2025): **High intra-laboratory reproducibility of nanopore sequencing in bacterial species underscores advances in its accuracy.** Microbial Genomics | [DOI 10.1099/mgen.0.001372](https://doi.org/10.1099/mgen.0.001372)

**nanobacta** uses a number of software, which should also be cited (see [**References**](#references) below).

## Table of contents<!-- omit from toc -->

- [Overview](#overview)
- [Two Assembly Approaches](#two-assembly-approaches)
- [Installation](#installation)
- [Usage](#usage)
  - [Full usage](#full-usage)
  - [Input data](#input-data)
- [Manuscript data](#manuscript-data)
- [Author](#author)
- [References](#references)
- [License](#license)

## Overview

![pic](misc/wf.png)

## Two Assembly Approaches  



|Approach and tools                                                                                                                                                 |Long-Read-Only                                            |Short-and-Long-Read                                                                                 |
|:------------------------------------------------------------------------------------------------------------------------------------------------------------------|:---------------------------------------------------------|:---------------------------------------------------------------------------------------------------|
|1. **Read Quality Control (optional):** <br><br>Read trimming, filtering, subsampling, and quality statistics <br>**Default Tools:** Porechop_abi, Filtlong, NanoQ |✔️                                                       |✔️                                                                                                 |
|2. **Long Read Assembly:** <br><br>**Default Tool:** Flye.                                                                                                             |✔️                                                       |✔️                                                                                                 |
|3. **Genome Reorientation (optional):** <br><br>**Default Tool:** Dnaapler                                                                                             |✔️                                                       |✔️                                                                                                 |
|4. **Polishing with long reads (optional):** <br><br>**Default Tool:**  Medaka2 (model: r1041_e82_400bps_bacterial_methylation).                                                         |✔️                                                       |✔️                                                                                                 |
|5. **Polishing with short reads:** <br><br>**Default Tools:** Fastp (trimming), and Polypolish, and Pypolca (polishing)                                    | ❌                                                        |✔️                                                                                                 |
|6. **Assembly Filtering and QC:** <br><br>Remove low-quality contigs or contamination, e.g. Removes contigs below threshold coverage and length or matching Lambda DNA.|✔️                                                       |✔️                                                                                                 |
|7. **Plasmid Recovery (optional):** <br><br>**Default tool:** Plassembler                                                                                             |✔️ (long mode)                                            |✔️ (hybrid mode)                                                                                    |
|**<br>Usage:** <br><br>                                                                                                                                                              |                                                          |                                                                                                    |
|**Command for a single sample**                                                                                                                                      |``nanobacta -l </path/2/long_reads> -o <working_dir>``        |``nanobacta -l </path/2/long_reads> -1 </path/2/illumina_r1> -2 </path/2/illumina_r2> -o <working_dir>``|
|**Command for multiple samples** <br><br>👉Here you must provide a [sample sheet](https://gitlab.com/mostafaabdelglil/nanobacta/-/blob/main/template_nanobacta.xlsx?ref_type=heads)<br><br>👉 Pay attention to the Column "data_type". [See note below](#input-data)                                                                                                             | ``nanobacta -i <sample_table.xlsx> -f excel -o <working_dir>``| ``nanobacta -i <sample_table.xlsx> -f excel -o <working_dir> ``                                         |

## Installation

You will need to install ``snakemake``. The following snakemake versions were tested:  ``7.28.2`` & ``8.10.0`` && ``8.25.3``. **It is recommended to use any of the tested versions.**

```bash
# Install and activate snakemake using mamba or conda
conda create -n nanobacta_env -c conda-forge -c bioconda  snakemake==8.25.3 snakemake-wrapper-utils

# Activate the conda environment
conda activate nanobacta_env 

# Obtain the nanobacta workflow, release version 0.2.0
git clone https://gitlab.com/FLI_Bioinfo/nanobacta.git --branch v0.2.0 $CONDA_PREFIX/opt/nanobacta

# Link nanobacta executable somewhere in your $PATH e.g.
ln -s $CONDA_PREFIX/opt/nanobacta/bin/nanobacta $CONDA_PREFIX/bin/ 

# Call nanobacta as follow: 
nanobacta -h 
```

## Usage

### Full usage

```bash
Nanobacta: Assemble Oxford Nanopore sequencing data of bacterial genomes
------------------------------------------------------------------------------
Version    : 0.2.0 - 15-12-2024
Author     : Mostafa Abdel-Glil <mostafa.abdelglil@fli.de>
Source code: https://gitlab.com/FLI_Bioinfo/nanobacta
------------------------------------------------------------------------------
USAGE:
   nanobacta -l <long_reads> -o <working_dir>                                     # One sample - nanopore only
   nanobacta -l <long_reads> -1 <illumina_r1> -2 <illumina_r2> -o <working_dir>   # One sample - nanopore + short reads
   nanobacta -i <sample_table.xlsx> -f excel -o <working_dir>                     # multiple samples
------------------------------------------------------------------------------
INPUT:
   SINGLE SAMPLE
   -l,  --long_reads XXX      Nanopore reads in fastq format - must be compressed in gz format
   -1,  --illumina_r1 XXX     Forward read of illumina - must be compressed in gz format
   -2,  --illumina_r2 XXX     Reverse read of illumina - must be compressed in gz format
   -n,  --name XXX            Sample name. Default: sample
   MULTIPLE SAMPLES
   -i, --input_table XXX      FILE specifies samples, data types and paths to fastq files
                               Pattern: sample,data_type,nanopore,illumina_read1,illumina_read2
   -f, --table_format XXX      Format of sample table '-i'. Select between {excel,csv,tsv}
OUTPUT:
   -o, --output-directory XXX Working directory (default: output_dir_[time stamp]/)
   -w, --overwrite            Overwrite existing directory. Useful to append results to previous runs
WORKFLOW:
   MODULES 
   --read_qc BOOL             [True|False] - qc nanopore reads with filtlong, porechop and nanoq. (Default: True)
   --long_read_polish BOOL    [True|False] - Polish assemblies with long reads. (Default: True)
   --short_read_polish BOOL   [True|False] - Polish assemblies with short reads. (Default: True)
   --rotate_genome BOOL       [True|False] - use dnaapler to reorintate circularized contigs. (Default: True)
   --assemble_plasmids BOOL   [True|False] - Assemble plasmids with Plassembler. (Default: True)
SETTINGS:
   READ QC 
   --use_porechop BOOL        [True|False] - use Porechop_abi for adapter trimming. (Default: True)
   --subsample_w_rasusa BOOL  [True|False] - use rasusa for read subsampling. (Default: False)
   --use_filtlong BOOL        [True|False] - use Filtlong for read filtering. (Default: True)
   --porechop_args XXX        Arguments to be passed to porechop_abi. (Default '')
   --rasusa_args XXX          Rasusa Arguments. (Default '-c 100 -g 5MB -O g')
   --filtlong_args XXX        Filtlong Arguments. (Default '--min_mean_q 10 -t 400000000 --min_length 1000 -p 95')
   ASSEMBLY
   --flye_args XXX            Arguments to be passed to Flye. (Default '-i 3')
   POLISHING 
   --use_racon BOOL           [True|False] - Polish assemblies with racon. (Default: False)
   --racon_iteration N        Number of polishing iteration with Racon. (Default: 2)
   --medaka_model XXX         Medaka model. Default: r1041_e82_400bps_bacterial_methylation
   --use_polypolish BOOL      [True|False] - Polish assemblies with Polypolish. (Default: True)
   --polypolish_iteration N   Number of polishing iteration with Polypolish. (Default: 1)
   --pypolca_args XXX         Arguments to be passed to Pypolca. (Default: '')
   ASSEMBLY Filtering + QC 
   --clean_assemblies BOOL    [True|False] - Filter out DCS sequences. (Default: True)
   --min_cov N                Coverage cutoff. Discard contigs with coverage below this value. (Default: 5)
   --min_len N                Length cutoff. Discard contigs with length below this value. (Default: 0)
   --use_qualimap BOOL        [True|False] - qc assembly with qualimap. (Default: False)
   --qualimap_args XXX        Arguments to be passed to Qualimap. (Default: --java-mem-size=5G)
   PLASMID ASSEMBLY
   --plassembler_db  XXX      Plassembler database. (Default: )
   --plassembler_args XXX     Arguments to be passed to Plassembler. (Default: '')
EXECUTION:
   -X, --do_not_run            Do not execute snakemake workflow after configuration (default OFF)
   -t, --threads N             Number of threads to use when executing the workflow (default: 256)
   --conda-prefix XX           Directory to store conda environments and their archives (default: nanobacta/condaenvs)
GENERAL:
   -h, --help                  Show this help message and exit
   --check_dep                 Check if dependencies are installed and correctly configured, then exit
   --quiet                     Suppress nanobacta messages. Report only warnings, errors and the snakemake call
   --version                   Show nanobacta version number and exit
```

### Input data

- **Single sample**
  - **Long read only processing**
    - use flag `-l` with the path to ONT fastq data (in ``*.gz`` format).  
  
        ```bash
        nanobacta -l </path/2/long_reads> -o <working_dir>
        ```

  - **Short and long read processing**
  
    - use flag `-l` with ONT reads, and flags ``-1`` and -``2`` for Illumina reads (all in ``*.gz`` format).  

        ```bash
        nanobacta -l </path/2/long_reads> -1 </path/2/illumina_r1> -2 </path/2/illumina_r2> -o <working_dir>
        ```

- **Multiple samples**
  - Use a **sample table**. A template excel file is [AVAILABLE HERE]( https://gitlab.com/mostafaabdelglil/nanobacta/-/blob/main/template_nanobacta.xlsx?ref_type=heads)
  - Table headers are: sample,data_type,nanopore,illumina_read1,illumina_read2
    - **Column 1**: sample -> sample name
    - **Column 2**: data_type -> 👉 Either "hybrid" or "nanopore". Choose "nanopore" for Long read only processing. Choose "hybrid" for short and long read processing.
    - **Column 3**: Path to nanopore read (``*.gz`` format)
    - **Column 4**: Path to forward Illumina read (``*.gz`` format)
    - **Column 5**: Path to reverse Illumina read (``*.gz`` format)
  - Processing multiple samples can be done as follow for both types of analysis, the "Long read only" and "Short and long read" analysis. 👉 Pay attention to the Column "data_type".

    ```bash
    nanobacta -i <sample_table.xlsx> -f excel -o <working_dir>  
    ```

## Manuscript data

Nanobacta has been applied to evaluate the intra-laboratory reproducibility of nanopore sequencing in different bacterial species. Accessions to the raw sequencing data and the genome assemblies generated are [available here](manuscript.md)  


## Author

- Mostafa Abdel-Glil (@mostafaabdelglil)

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

[BSD 3-Clause license](https://opensource.org/license/bsd-3-clause/) - Copyright © 2022-Present Mostafa Abdel-Glil
