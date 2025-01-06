[![stablity](https://img.shields.io/badge/Stability-Beta%20release-orange.svg?style=flat-square)](https://gitlab.com/FLI_Bioinfo/nanobacta/-/releases) 
[![License](https://img.shields.io/badge/License-BSD_3--Clause-blue.svg)](https://opensource.org/licenses/BSD-3-Clause) 
[![Snakemake](https://img.shields.io/badge/Snakemake-≥7.25.3-brightgreen.svg)](https://snakemake.github.io)
[![release](https://gitlab.com/FLI_bioinfo/nanobacta/-/badges/release.svg)](https://gitlab.com/FLI_Bioinfo/nanobacta/-/releases)
[![Coverage](https://gitlab.com/FLI_bioinfo/clostyper/badges/master/coverage.svg?job=coverage)]()
[![Pipeline status](https://gitlab.com/FLI_bioinfo/nanobacta/badges/master/pipeline.svg)]()
[![releases](https://badgen.net/gitlab/releases/FLI_bioinfo/nanobacta)](https://badgen.net/gitlab/releases/FLI_bioinfo/nanobacta)
[![os](https://img.shields.io/badge/OS-Linux-brightgreen)]()

# `Nanobacta` - Assemble Oxford Nanopore sequencing data of bacterial genomes<!-- omit from toc -->

``nanobacta`` is a tool designed for assembling bacterial genomes from Oxford Nanopore sequencing data. It provides a  workflow for both approches: **long-read-only assemblies** and **hybrid assemblies (short and long reads)**.

This assembly workflow was used to **evaluate reproducibility of nanopore sequencing**.

The manuscript detailing our analysis and results: **High intra-laboratory reproducibility of nanopore sequencing in bacterial species underscores advances in its accuracy**

## Table of contents<!-- omit from toc -->

- [Overview](#overview)
- [Key Features](#key-features)
  - [Two Assembly Approaches](#two-assembly-approaches)
    - [Long-Read-Only Approach](#long-read-only-approach)
    - [Short-and-Long-Read Approach](#short-and-long-read-approach)
- [Installation](#installation)
- [Usage](#usage)
  - [Full usage](#full-usage)
  - [Input](#input)
- [Manuscript Data](#manuscript-data)
  - [Basecalled Nanopore FASTQ data](#basecalled-nanopore-fastq-data)
  - [Illumina MiSeq Data](#illumina-miseq-data)
  - [Assemblies from long read only approach](#assemblies-from-long-read-only-approach)
  - [Assemblies from short and long read approach](#assemblies-from-short-and-long-read-approach)
- [License](#license)

## Overview

![pic](misc/wf.png)

## Key Features

### Two Assembly Approaches  


#### Long-Read-Only Approach  

- Utilizes exclusively Nanopore long reads for assembly and polishing.

1. **Read Quality Control** (optional):
   - Read trimming, filtering, subsampling, and quality statistics
   - Tools: Porechop_abi, Filtlong, Rasusa, NanoQ
2. **Long Read Assembly**:
   - Generate genome assembly using Flye.
3. **Polishing** (optional):
   - Correct errors using long-read polishers like Racon and Medaka.
4. **Genome Reorientation** (optional):
   - Use Dnaapler for correct genome orientation.
5. **Assembly Filtering and QC**:
   - Remove low-quality contigs or contamination, e.g. Removes contigs below threshold coverage and length or matching Lambda DNA.
6. **Plasmid Recovery** (optional):
   - Use Plassembler for detecting plasmids.

#### Short-and-Long-Read Approach  

* Follow the steps above, adding a step of error correction with short reads (Step: Polishing above)
* Tools: Short-read trimming and polishing using Fastp, Polypolish, and Pypolca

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
    nanobacta -i <sample_table.xlsx> -f excel -o <working_dir>  
    ```

## Manuscript Data

### Basecalled Nanopore FASTQ data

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

|DNA replicates (Nanopore)|Flowcell   |Sequencing kit|SRA accession                                                    |
|:------------------------|:----------|:-------------|:----------------------------------------------------------------|
|ATCC25922_Rep1_ONT       |FLO-MIN114 |SQK-NBD114.24 |[SRR30655755](https://www.ncbi.nlm.nih.gov/sra/?term=SRR30655755)|
|ATCC25922_Rep2_ONT       |FLO-MIN114 |SQK-NBD114.24 |[SRR30655754](https://www.ncbi.nlm.nih.gov/sra/?term=SRR30655754)|
|ATCC25922_Rep3_ONT       |FLO-MIN114 |SQK-NBD114.24 |[SRR30655753](https://www.ncbi.nlm.nih.gov/sra/?term=SRR30655753)|
|ATCC25922_Rep4_ONT       |FLO-FLG114 |SQK-NBD114.24 |[SRR30655752](https://www.ncbi.nlm.nih.gov/sra/?term=SRR30655752)|
|ATCC25922_Rep5_ONT       |FLO-FLG114 |SQK-NBD114.24 |[SRR30655751](https://www.ncbi.nlm.nih.gov/sra/?term=SRR30655751)|
|ATCC25922_Rep6_ONT       |FLO-MIN114 |SQK-RBK114.24 |[SRR31896192](https://www.ncbi.nlm.nih.gov/sra/?term=SRR31896192)|
|ATCC25922_Rep7_ONT       |FLO-MIN114 |SQK-RBK114.24 |[SRR31896181](https://www.ncbi.nlm.nih.gov/sra/?term=SRR31896181)|
|ATCC25922_Rep8_ONT       |FLO-MIN114 |SQK-RBK114.24 |[SRR31896175](https://www.ncbi.nlm.nih.gov/sra/?term=SRR31896175)|
|ATCC35218_Rep1_ONT       |FLO-MIN114 |SQK-NBD114.24 |[SRR30655749](https://www.ncbi.nlm.nih.gov/sra/?term=SRR30655749)|
|ATCC35218_Rep2_ONT       |FLO-MIN114 |SQK-NBD114.24 |[SRR30655748](https://www.ncbi.nlm.nih.gov/sra/?term=SRR30655748)|
|ATCC35218_Rep3_ONT       |FLO-MIN114 |SQK-NBD114.24 |[SRR30655746](https://www.ncbi.nlm.nih.gov/sra/?term=SRR30655746)|
|ATCC35218_Rep4_ONT       |FLO-FLG114 |SQK-NBD114.24 |[SRR30655745](https://www.ncbi.nlm.nih.gov/sra/?term=SRR30655745)|
|ATCC35218_Rep5_ONT       |FLO-FLG114 |SQK-NBD114.24 |[SRR30655744](https://www.ncbi.nlm.nih.gov/sra/?term=SRR30655744)|
|ATCC35218_Rep6_ONT       |FLO-MIN114 |SQK-RBK114.24 |[SRR31896232](https://www.ncbi.nlm.nih.gov/sra/?term=SRR31896232)|
|ATCC35218_Rep7_ONT       |FLO-MIN114 |SQK-RBK114.24 |[SRR31896231](https://www.ncbi.nlm.nih.gov/sra/?term=SRR31896231)|
|ATCC35218_Rep8_ONT       |FLO-MIN114 |SQK-RBK114.24 |[SRR31896230](https://www.ncbi.nlm.nih.gov/sra/?term=SRR31896230)|
|DSM18211_Rep1_ONT        |FLO-MIN114 |SQK-NBD114.24 |[SRR30655747](https://www.ncbi.nlm.nih.gov/sra/?term=SRR30655747)|
|DSM18211_Rep2_ONT        |FLO-MIN114 |SQK-NBD114.24 |[SRR30655736](https://www.ncbi.nlm.nih.gov/sra/?term=SRR30655736)|
|DSM18211_Rep3_ONT        |FLO-MIN114 |SQK-NBD114.24 |[SRR30655735](https://www.ncbi.nlm.nih.gov/sra/?term=SRR30655735)|
|DSM18211_Rep4_ONT        |FLO-FLG114 |SQK-NBD114.24 |[SRR30655759](https://www.ncbi.nlm.nih.gov/sra/?term=SRR30655759)|
|DSM18211_Rep5_ONT        |FLO-FLG114 |SQK-NBD114.24 |[SRR30655758](https://www.ncbi.nlm.nih.gov/sra/?term=SRR30655758)|
|DSM18211_Rep6_ONT        |FLO-MIN114 |SQK-RBK114.24 |[SRR31896223](https://www.ncbi.nlm.nih.gov/sra/?term=SRR31896223)|
|DSM18211_Rep7_ONT        |FLO-MIN114 |SQK-RBK114.24 |[SRR31896222](https://www.ncbi.nlm.nih.gov/sra/?term=SRR31896222)|
|DSM18211_Rep8_ONT        |FLO-MIN114 |SQK-RBK114.24 |[SRR31896221](https://www.ncbi.nlm.nih.gov/sra/?term=SRR31896221)|
|DSM30007_Rep1_ONT        |FLO-MIN114 |SQK-NBD114.24 |[SRR30655742](https://www.ncbi.nlm.nih.gov/sra/?term=SRR30655742)|
|DSM30007_Rep2_ONT        |FLO-MIN114 |SQK-NBD114.24 |[SRR30655741](https://www.ncbi.nlm.nih.gov/sra/?term=SRR30655741)|
|DSM30007_Rep3_ONT        |FLO-MIN114 |SQK-NBD114.24 |[SRR30655740](https://www.ncbi.nlm.nih.gov/sra/?term=SRR30655740)|
|DSM30007_Rep4_ONT        |FLO-FLG114 |SQK-NBD114.24 |[SRR30655739](https://www.ncbi.nlm.nih.gov/sra/?term=SRR30655739)|
|DSM30007_Rep5_ONT        |FLO-FLG114 |SQK-NBD114.24 |[SRR30655738](https://www.ncbi.nlm.nih.gov/sra/?term=SRR30655738)|
|DSM30007_Rep6_ONT        |FLO-MIN114 |SQK-RBK114.24 |[SRR31896215](https://www.ncbi.nlm.nih.gov/sra/?term=SRR31896215)|
|DSM30007_Rep7_ONT        |FLO-MIN114 |SQK-RBK114.24 |[SRR31896213](https://www.ncbi.nlm.nih.gov/sra/?term=SRR31896213)|
|DSM30007_Rep8_ONT        |FLO-MIN114 |SQK-RBK114.24 |[SRR31896212](https://www.ncbi.nlm.nih.gov/sra/?term=SRR31896212)|
|DSM30104_Rep1_ONT        |FLO-MIN114 |SQK-NBD114.24 |[SRR30655733](https://www.ncbi.nlm.nih.gov/sra/?term=SRR30655733)|
|DSM30104_Rep2_ONT        |FLO-MIN114 |SQK-NBD114.24 |[SRR30655732](https://www.ncbi.nlm.nih.gov/sra/?term=SRR30655732)|
|DSM30104_Rep3_ONT        |FLO-MIN114 |SQK-NBD114.24 |[SRR30655731](https://www.ncbi.nlm.nih.gov/sra/?term=SRR30655731)|
|DSM30104_Rep4_ONT        |FLO-FLG114 |SQK-NBD114.24 |[SRR30655730](https://www.ncbi.nlm.nih.gov/sra/?term=SRR30655730)|
|DSM30104_Rep5_ONT        |FLO-FLG114 |SQK-NBD114.24 |[SRR30655757](https://www.ncbi.nlm.nih.gov/sra/?term=SRR30655757)|
|DSM30104_Rep6_ONT        |FLO-MIN114 |SQK-RBK114.24 |[SRR31896206](https://www.ncbi.nlm.nih.gov/sra/?term=SRR31896206)|
|DSM30104_Rep7_ONT        |FLO-MIN114 |SQK-RBK114.24 |[SRR31896205](https://www.ncbi.nlm.nih.gov/sra/?term=SRR31896205)|
|DSM30104_Rep8_ONT        |FLO-MIN114 |SQK-RBK114.24 |[SRR31896204](https://www.ncbi.nlm.nih.gov/sra/?term=SRR31896204)|


### Illumina MiSeq Data

|DNA replicates (Illumina)|SRA accession                                                    |
|:------------------------|:----------------------------------------------------------------|
|17Y0242_Rep1_ILL         |[SRR31896202](https://www.ncbi.nlm.nih.gov/sra/?term=SRR31896202)|
|17Y0242_Rep2_ILL         |[SRR31896201](https://www.ncbi.nlm.nih.gov/sra/?term=SRR31896201)|
|17Y0242_Rep3_ILL         |[SRR31896200](https://www.ncbi.nlm.nih.gov/sra/?term=SRR31896200)|
|17Y0242_Rep4_ILL         |[SRR31896199](https://www.ncbi.nlm.nih.gov/sra/?term=SRR31896199)|
|17Y0242_Rep5_ILL         |[SRR31896198](https://www.ncbi.nlm.nih.gov/sra/?term=SRR31896198)|
|17Y0243_Rep1_ILL         |[SRR31896197](https://www.ncbi.nlm.nih.gov/sra/?term=SRR31896197)|
|17Y0243_Rep2_ILL         |[SRR31896196](https://www.ncbi.nlm.nih.gov/sra/?term=SRR31896196)|
|17Y0243_Rep3_ILL         |[SRR31896195](https://www.ncbi.nlm.nih.gov/sra/?term=SRR31896195)|
|17Y0243_Rep4_ILL         |[SRR31896194](https://www.ncbi.nlm.nih.gov/sra/?term=SRR31896194)|
|17Y0243_Rep5_ILL         |[SRR31896193](https://www.ncbi.nlm.nih.gov/sra/?term=SRR31896193)|
|13RY0008_Rep1_ILL        |[SRR31896191](https://www.ncbi.nlm.nih.gov/sra/?term=SRR31896191)|
|13RY0008_Rep2_ILL        |[SRR31896190](https://www.ncbi.nlm.nih.gov/sra/?term=SRR31896190)|
|13RY0008_Rep3_ILL        |[SRR31896189](https://www.ncbi.nlm.nih.gov/sra/?term=SRR31896189)|
|13RY0008_Rep4_ILL        |[SRR31896188](https://www.ncbi.nlm.nih.gov/sra/?term=SRR31896188)|
|13RY0008_Rep5_ILL        |[SRR31896187](https://www.ncbi.nlm.nih.gov/sra/?term=SRR31896187)|
|18Y0001_Rep1_ILL         |[SRR31896186](https://www.ncbi.nlm.nih.gov/sra/?term=SRR31896186)|
|18Y0001_Rep2_ILL         |[SRR31896185](https://www.ncbi.nlm.nih.gov/sra/?term=SRR31896185)|
|18Y0001_Rep3_ILL         |[SRR31896184](https://www.ncbi.nlm.nih.gov/sra/?term=SRR31896184)|
|18Y0001_Rep4_ILL         |[SRR31896183](https://www.ncbi.nlm.nih.gov/sra/?term=SRR31896183)|
|18Y0001_Rep5_ILL         |[SRR31896182](https://www.ncbi.nlm.nih.gov/sra/?term=SRR31896182)|
|14RY0049_Rep1_ILL        |[SRR31896180](https://www.ncbi.nlm.nih.gov/sra/?term=SRR31896180)|
|14RY0049_Rep2_ILL        |[SRR31896179](https://www.ncbi.nlm.nih.gov/sra/?term=SRR31896179)|
|14RY0049_Rep3_ILL        |[SRR31896178](https://www.ncbi.nlm.nih.gov/sra/?term=SRR31896178)|
|14RY0049_Rep4_ILL        |[SRR31896177](https://www.ncbi.nlm.nih.gov/sra/?term=SRR31896177)|
|14RY0049_Rep5_ILL        |[SRR31896176](https://www.ncbi.nlm.nih.gov/sra/?term=SRR31896176)|

### Assemblies from long read only approach

[Genome assemblies (Chromosome only) using long read only approach](https://zenodo.org/records/13789020)


### Assemblies from short and long read approach

[Genome assemblies (Chromosome only) using combined short and long read approach](https://zenodo.org/records/13789020)


## License

[BSD 3-Clause license](https://opensource.org/license/bsd-3-clause/) - Copyright © 2022-Present Mostafa Abdel-Glil
