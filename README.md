[![stablity](https://img.shields.io/badge/Stability-Beta%20release-orange.svg?style=flat-square)](https://gitlab.com/FLI_Bioinfo/nanobacta/-/releases) 
[![License](https://img.shields.io/badge/License-BSD_3--Clause-blue.svg)](https://opensource.org/licenses/BSD-3-Clause) 
[![Snakemake](https://img.shields.io/badge/Snakemake-≥7.25.3-brightgreen.svg)](https://snakemake.github.io)
[![release](https://gitlab.com/FLI_bioinfo/nanobacta/-/badges/release.svg)](https://gitlab.com/FLI_Bioinfo/nanobacta/-/releases)
[![Coverage](https://gitlab.com/FLI_bioinfo/clostyper/badges/master/coverage.svg?job=coverage)]()
[![Pipeline status](https://gitlab.com/FLI_bioinfo/nanobacta/badges/master/pipeline.svg)]()
[![releases](https://badgen.net/gitlab/releases/FLI_bioinfo/nanobacta)](https://badgen.net/gitlab/releases/FLI_bioinfo/nanobacta)
[![os](https://img.shields.io/badge/OS-Linux-brightgreen)]()

# Nanopore reproducibility <!-- omit from toc -->

This repository contains the assembly workflow used to **evaluate reproducibility of nanopore sequencing with and without short-read polishing**.

The manuscript detailing our analysis and results:  

_**Do Both! High intra-laboratory reproducibility of nanopore sequencing in bacterial species underscores advances in sequencing accuracy and superior performance of combined short and long reads**_

## Table of contents<!-- omit from toc -->

- [Overview](#overview)
- [Installation](#installation)
- [Usage](#usage)
  - [Full usage](#full-usage)
  - [Input](#input)
- [Manuscript Data](#manuscript-data)
  - [IDs and sample names](#ids-and-sample-names)
  - [Basecalled FASTQ data](#basecalled-fastq-data)
  - [Illumina MiSeq Data](#illumina-miseq-data)
  - [Assemblies from long read only approach](#assemblies-from-long-read-only-approach)
  - [Assemblies from short and long read approach](#assemblies-from-short-and-long-read-approach)
- [License](#license)

## Overview

![pic](misc/wf.png)

## Installation

```bash
# Install and activate snakemake
mamba create -n snakemake -c conda-forge -c bioconda  snakemake==8.10.0 snakemake-wrapper-utils
conda activate snakemake 

# Obtain the nanobacta workflow 
git clone https://gitlab.com/FLI_Bioinfo/nanobacta.git
# Call nanobacta as follow: 
bash ./nanobacta/bin/nanobacta -h 

# (optionally) link nanobacta executable somewhere in your $PATH e.g.
ln -s `pwd`/nanobacta/bin/nanobacta $CONDA_PREFIX/bin/ 
```

## Usage

### Full usage

```bash
Nanobacta: Assemble Oxford Nanopore sequencing data of bacterial genomes
------------------------------------------------------------------------------
Version    : 0.1.0 - 02-12-2022 beta
Author     : Mostafa Abdel-Glil <mostafa.abdelglil@fli.de>
Source code: https://gitlab.com/FLI_Bioinfo/nanobacta
------------------------------------------------------------------------------
USAGE:
   nanobacta -l <long_reads> -o <working_dir>                                     # One sample - nanopore only
   nanobacta -l <long_reads> -1 <illumina_r1> -2 <illumina_r2> -o <working_dir>   # One sample - nanopore + short reads
   nanobacta -t <sample_table.xlsx> -f excel -o <working_dir>                     # multiple samples
------------------------------------------------------------------------------
INPUT:
   SINGLE SAMPLE
   -l,  --long_reads XXX      Nanopore reads in fastq format - must be compressed in gz format
   -1,  --illumina_r1 XXX     Forward read of illumina - must be compressed in gz format
   -2,  --illumina_r2 XXX     Reverse read of illumina - must be compressed in gz format
   -n,  --name XXX            Sample name. Default: sample
   MULTIPLE SAMPLES
   -t, --sample_table XXX      FILE specifies samples, data types and paths to fastq files
                               Pattern: sample,data_type,nanopore,illumina_read1,illumina_read2
   -f, --table_format XXX      Format of sample table '-t'. Select between {excel,csv,tsv} (default: tsv)
OUTPUT:
   -o, --output-directory XXX Working directory (default: output_dir_[time stamp]/)
   -w, --overwrite            Overwrite existing directory. Useful to append results to previous runs
WORKFLOW:
   MODULES 
   --read_qc BOOL             [True|False] - qc nanopore reads with filtlong, porechop and nanoq. (Default: True)
   --assembly_qc BOOL         [True|False] - qc assembly with qualimap and seqkit. (Default: True)
   --long_read_polish BOOL    [True|False] - Polish assemblies with long reads. (Default: True)
   --short_read_polish BOOL   [True|False] - Polish assemblies with short reads. (Default: True)
   --rotate_genome BOOL       [True|False] - use dnaapler to reorintate circularized contigs. (Default: True)
   READ QC + ASSEMBLY
   --filtlong_args XXX        Filtlong Arguments. Default '--min_mean_q 10 -t 400000000 --min_length 1000 -p 95'
   --use_porechop BOOL        [True|False] - use Porechop for adapter trimming. (Default: True)
   --porechop_args XXX        Arguments to be passed to porechop. (Default '')
   --flye_args XXX            Arguments to be passed to Flye. (Default '')
   POLISHING 
   --use_racon BOOL           [True|False] - Polish assemblies with racon. (Default: False)
   --racon_iteration N        Number of polishing iteration with Racon. (Default: 2)
   --medaka_model XXX         Medaka model. Default: r1041_e82_400bps_sup_v4.3.0
   --use_polypolish BOOL      [True|False] - Polish assemblies with Polypolish. (Default: True)
   --polypolish_iteration N   Number of polishing iteration with Polypolish. (Default: 1)
   --pypolca_args XXX         Arguments to be passed to Pypolca. (Default: '')
   ASSEMBLY QC 
   --clean_assemblies BOOL    [True|False] - Filter out DCS sequences. (Default: True)
   --min_cov N                Coverage cutoff. Discard contigs with coverage below this value. (Default: 5)
   --min_len N                Length cutoff. Discard contigs with length below this value. (Default: 0)
   --qualimap_args XXX        Arguments to be passed to Qualimap. (Default: --java-mem-size=5G)
   PLASMID ASSEMBLY
   --assemble_plasmids BOOL   [True|False] - Assemble plasmids with Plassembler. (Default: True)
   --plassembler_db  XXX      Plassembler database. (Default: )
   --plassembler_args XXX     Arguments to be passed to Plassembler. (Default: '')
EXECUTION:
   -X, --do_not_run            Do not execute snakemake workflow after configuration (default OFF)
   -T, --threads N             Number of threads to use when executing the workflow (default: 256)
   --conda-prefix XX           Directory to store conda environments and their archives (default: nanobacta/condaenvs)
GENERAL:
   -h, --help                  Show this help message and exit
   --check_dep                 Check if dependencies are installed and correctly configured, then exit
   --quiet                     Suppress nanobacta messages. Report only warnings, errors and the snakemake call
   --version                   Show nanobacta version number and exit
```

### Input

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
    nanobacta -t <sample_table.xlsx> -f excel -o <working_dir>  
    ```

## Manuscript Data

### IDs and sample names

|Replicate     |Sample id per run |DNA Sample        |
|:-------------|:-----------------|:-----------------|
|ATCC25922_Rep1|17Y0242           |N0060-17Y0242-D02 |
|ATCC25922_Rep2|17Y0242           |N0061-17Y0242-D02 |
|ATCC25922_Rep3|17Y0242           |N0062-17Y0242-D02 |
|ATCC25922_Rep4|17Y0242           |N0068-17Y0242-D02 |
|ATCC25922_Rep5|17Y0242           |N0073-17Y0242-D02 |
|ATCC35218_Rep1|17Y0243           |N0060-17Y0243-D01 |
|ATCC35218_Rep2|17Y0243           |N0061-17Y0243-D01 |
|ATCC35218_Rep3|17Y0243           |N0062-17Y0243-D01 |
|ATCC35218_Rep4|17Y0243           |N0063-17Y0243-D01 |
|ATCC35218_Rep5|17Y0243           |N0065-17Y0243-D01 |
|DSM18211_Rep1 |13RY0008          |N0051-13RY0008-D01|
|DSM18211_Rep2 |13RY0008          |N0052-13RY0008-D01|
|DSM18211_Rep3 |13RY0008          |N0060-13RY0008-D01|
|DSM18211_Rep4 |13RY0008          |N0061-13RY0008-D01|
|DSM18211_Rep5 |13RY0008          |N0062-13RY0008-D01|
|DSM30007_Rep1 |18Y0001           |N0060-18Y0001-D03 |
|DSM30007_Rep2 |18Y0001           |N0061-18Y0001-D03 |
|DSM30007_Rep3 |18Y0001           |N0062-18Y0001-D03 |
|DSM30007_Rep4 |18Y0001           |N0064-18Y0001-D03 |
|DSM30007_Rep5 |18Y0001           |N0066-18Y0001-D03 |
|DSM30104_Rep1 |14RY0049          |N0060-14RY0049-D01|
|DSM30104_Rep2 |14RY0049          |N0061-14RY0049-D01|
|DSM30104_Rep3 |14RY0049          |N0062-14RY0049-D01|
|DSM30104_Rep4 |14RY0049          |N0067-14RY0049-D01|
|DSM30104_Rep5 |14RY0049          |N0072-14RY0049-D01|

### Basecalled FASTQ data

- Basecall command

```bash
# dorado v0.5.0

# FLO-MIN114
dorado basecaller --kit-name SQK-NBD114-24 --sample-sheet <sample_sheet> -r dna_r10.4.1_e8.2_400bps_sup@v4.3.0 <sequencing_run> > calls.bam

dorado demux calls.bam --sample-sheet <sample_sheet> --output-dir <dir> --kit-name SQK-NBD114-24 --emit-fastq

# FLO-FLG114 
dorado basecaller --kit-name SQK-NBD114-24 --sample-sheet <sample_sheet> -r dna_r10.4.1_e8.2_400bps_sup@v4.3.0 <sequencing_run> > calls.bam

samtools fastq calls.bam | seqkit rmdup -o <sample_fastq>

```

|DNA replicates|Basecalled ONT Reads |SRA accession                                                      |
|:-------------|:--------------------|:------------------------------------------------------------------|
|ATCC25922_Rep1|N0060-17Y0242-D02    |[SRR30655755](https://dataview.ncbi.nlm.nih.gov/object/SRR30655755)|
|ATCC25922_Rep2|N0061-17Y0242-D02    |[SRR30655754](https://dataview.ncbi.nlm.nih.gov/object/SRR30655754)|
|ATCC25922_Rep3|N0062-17Y0242-D02    |[SRR30655753](https://dataview.ncbi.nlm.nih.gov/object/SRR30655753)|
|ATCC25922_Rep4|N0068-17Y0242-D02    |[SRR30655752](https://dataview.ncbi.nlm.nih.gov/object/SRR30655752)|
|ATCC25922_Rep5|N0073-17Y0242-D02    |[SRR30655751](https://dataview.ncbi.nlm.nih.gov/object/SRR30655751)|
|ATCC35218_Rep1|N0060-17Y0243-D01    |[SRR30655749](https://dataview.ncbi.nlm.nih.gov/object/SRR30655749)|
|ATCC35218_Rep2|N0061-17Y0243-D01    |[SRR30655748](https://dataview.ncbi.nlm.nih.gov/object/SRR30655748)|
|ATCC35218_Rep3|N0062-17Y0243-D01    |[SRR30655746](https://dataview.ncbi.nlm.nih.gov/object/SRR30655746)|
|ATCC35218_Rep4|N0063-17Y0243-D01    |[SRR30655745](https://dataview.ncbi.nlm.nih.gov/object/SRR30655745)|
|ATCC35218_Rep5|N0065-17Y0243-D01    |[SRR30655744](https://dataview.ncbi.nlm.nih.gov/object/SRR30655744)|
|DSM18211_Rep1 |N0051-13RY0008-D01   |[SRR30655759](https://dataview.ncbi.nlm.nih.gov/object/SRR30655759)|
|DSM18211_Rep2 |N0052-13RY0008-D01   |[SRR30655758](https://dataview.ncbi.nlm.nih.gov/object/SRR30655758)|
|DSM18211_Rep3 |N0060-13RY0008-D01   |[SRR30655747](https://dataview.ncbi.nlm.nih.gov/object/SRR30655747)|
|DSM18211_Rep4 |N0061-13RY0008-D01   |[SRR30655736](https://dataview.ncbi.nlm.nih.gov/object/SRR30655736)|
|DSM18211_Rep5 |N0062-13RY0008-D01   |[SRR30655735](https://dataview.ncbi.nlm.nih.gov/object/SRR30655735)|
|DSM30007_Rep1 |N0060-18Y0001-D03    |[SRR30655742](https://dataview.ncbi.nlm.nih.gov/object/SRR30655742)|
|DSM30007_Rep2 |N0061-18Y0001-D03    |[SRR30655741](https://dataview.ncbi.nlm.nih.gov/object/SRR30655741)|
|DSM30007_Rep3 |N0062-18Y0001-D03    |[SRR30655740](https://dataview.ncbi.nlm.nih.gov/object/SRR30655740)|
|DSM30007_Rep4 |N0064-18Y0001-D03    |[SRR30655739](https://dataview.ncbi.nlm.nih.gov/object/SRR30655739)|
|DSM30007_Rep5 |N0066-18Y0001-D03    |[SRR30655738](https://dataview.ncbi.nlm.nih.gov/object/SRR30655738)|
|DSM30104_Rep1 |N0060-14RY0049-D01   |[SRR30655733](https://dataview.ncbi.nlm.nih.gov/object/SRR30655733)|
|DSM30104_Rep2 |N0061-14RY0049-D01   |[SRR30655732](https://dataview.ncbi.nlm.nih.gov/object/SRR30655732)|
|DSM30104_Rep3 |N0062-14RY0049-D01   |[SRR30655731](https://dataview.ncbi.nlm.nih.gov/object/SRR30655731)|
|DSM30104_Rep4 |N0067-14RY0049-D01   |[SRR30655730](https://dataview.ncbi.nlm.nih.gov/object/SRR30655730)|
|DSM30104_Rep5 |N0072-14RY0049-D01   |[SRR30655757](https://dataview.ncbi.nlm.nih.gov/object/SRR30655757)|

### Illumina MiSeq Data

|DNA samples|Illumina Reads                        |SRA accession                                                      |
|:----------|:-------------------------------------|:------------------------------------------------------------------|
|ATCC25922  |17Y0242-D02-L050-P050_S28_L001_R1_001 |[SRR30655750](https://dataview.ncbi.nlm.nih.gov/object/SRR30655750)|
|ATCC35218  |17Y0243-D01-L050-P050_S29_L001_R1_001 |[SRR30655743](https://dataview.ncbi.nlm.nih.gov/object/SRR30655743)|
|DSM18211   |13RY0008-D01-L050-P050_S32_L001_R1_001|[SRR30655734](https://dataview.ncbi.nlm.nih.gov/object/SRR30655734)|
|DSM30007   |18Y0001-D03-L050-P050_S30_L001_R1_001 |[SRR30655737](https://dataview.ncbi.nlm.nih.gov/object/SRR30655737)|
|DSM30104   |14RY0049-D01-L050-P050_S31_L001_R1_001|[SRR30655756](https://dataview.ncbi.nlm.nih.gov/object/SRR30655756)

### Assemblies from long read only approach

Genome assemblies (Chromosome only) using long read only approach

|Long read only assemblies|Zenodo Download link|
|:------------------------|:-------------------|
|N0051-13RY0008-D01_chr.fa|[Download](link)    |
|N0052-13RY0008-D01_chr.fa|[Download](link)    |
|N0060-13RY0008-D01_chr.fa|[Download](link)    |
|N0060-14RY0049-D01_chr.fa|[Download](link)    |
|N0060-17Y0242-D02_chr.fa |[Download](link)    |
|N0060-17Y0243-D01_chr.fa |[Download](link)    |
|N0060-18Y0001-D03_chr.fa |[Download](link)    |
|N0061-13RY0008-D01_chr.fa|[Download](link)    |
|N0061-14RY0049-D01_chr.fa|[Download](link)    |
|N0061-17Y0242-D02_chr.fa |[Download](link)    |
|N0061-17Y0243-D01_chr.fa |[Download](link)    |
|N0061-18Y0001-D03_chr.fa |[Download](link)    |
|N0062-13RY0008-D01_chr.fa|[Download](link)    |
|N0062-14RY0049-D01_chr.fa|[Download](link)    |
|N0062-17Y0242-D02_chr.fa |[Download](link)    |
|N0062-17Y0243-D01_chr.fa |[Download](link)    |
|N0062-18Y0001-D03_chr.fa |[Download](link)    |
|N0063-17Y0243-D01_chr.fa |[Download](link)    |
|N0064-18Y0001-D03_chr.fa |[Download](link)    |
|N0065-17Y0243-D01_chr.fa |[Download](link)    |
|N0066-18Y0001-D03_chr.fa |[Download](link)    |
|N0067-14RY0049-D01_chr.fa|[Download](link)    |
|N0068-17Y0242-D02_chr.fa |[Download](link)    |
|N0072-14RY0049-D01_chr.fa|[Download](link)    |
|N0073-17Y0242-D02_chr.fa |[Download](link)    |

### Assemblies from short and long read approach

Genome assemblies (Chromosome only) using combined short and long read approach

|Short and long read only assemblies|Zenodo Download link|
|:----------------------------------|:-------------------|
|N0051-13RY0008-D01_chr.fa          |[Download](link)    |
|N0052-13RY0008-D01_chr.fa          |[Download](link)    |
|N0060-13RY0008-D01_chr.fa          |[Download](link)    |
|N0060-14RY0049-D01_chr.fa          |[Download](link)    |
|N0060-17Y0242-D02_chr.fa           |[Download](link)    |
|N0060-17Y0243-D01_chr.fa           |[Download](link)    |
|N0060-18Y0001-D03_chr.fa           |[Download](link)    |
|N0061-13RY0008-D01_chr.fa          |[Download](link)    |
|N0061-14RY0049-D01_chr.fa          |[Download](link)    |
|N0061-17Y0242-D02_chr.fa           |[Download](link)    |
|N0061-17Y0243-D01_chr.fa           |[Download](link)    |
|N0061-18Y0001-D03_chr.fa           |[Download](link)    |
|N0062-13RY0008-D01_chr.fa          |[Download](link)    |
|N0062-14RY0049-D01_chr.fa          |[Download](link)    |
|N0062-17Y0242-D02_chr.fa           |[Download](link)    |
|N0062-17Y0243-D01_chr.fa           |[Download](link)    |
|N0062-18Y0001-D03_chr.fa           |[Download](link)    |
|N0063-17Y0243-D01_chr.fa           |[Download](link)    |
|N0064-18Y0001-D03_chr.fa           |[Download](link)    |
|N0065-17Y0243-D01_chr.fa           |[Download](link)    |
|N0066-18Y0001-D03_chr.fa           |[Download](link)    |
|N0067-14RY0049-D01_chr.fa          |[Download](link)    |
|N0068-17Y0242-D02_chr.fa           |[Download](link)    |
|N0072-14RY0049-D01_chr.fa          |[Download](link)    |
|N0073-17Y0242-D02_chr.fa           |[Download](link)    |

## License

[BSD 3-Clause license](https://opensource.org/license/bsd-3-clause/) - Copyright © 2022-Present Mostafa Abdel-Glil
