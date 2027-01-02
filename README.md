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
- [Settings](#settings)
- [Results](#results)
- [Data interpretation](#data-interpretation)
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

1. **Read preparation.** NanoQ reports statistics of the raw reads. Filtlong removes short and low-quality reads and keeps the best reads up to 100× the genome size, see [Genome size and read depth](#genome-size-and-read-depth). Porechop_ABI then trims the adapters. Rasusa can randomly subsample the reads before Filtlong (off by default).
2. **Assembly.** Flye assembles the long reads with its default settings for high-quality Nanopore reads (`--nano-hq`). The reads are then compared with the assembly. If they show a gap, Flye runs again with fewer reads, and the better assembly is used. See [Data interpretation](#data-interpretation).
3. **Reorientation.** Dnaapler rotates circular contigs so that they start with *dnaA* or *repA*. Contigs that are not a complete circle stay as they are.
4. **Long-read polishing.** Medaka polishes the assembly. Insertions of 50 bp or more are left out, because they could be wrong.
5. **Short-read polishing** (hybrid only). fastp trims the Illumina reads, then Polypolish and Pypolca polish the assembly.
6. **Assembly filter.** Contigs that consist of the ONT control strand (DCS) to at least half of their length are removed (`--clean_assemblies`, on by default). Contigs with a mean read coverage below `--min_cov` (default 5) or shorter than `--min_len` (default 0) are always removed, also with `--clean_assemblies false`.
7. **Plasmids** (off by default). Plassembler assembles plasmids separately, because long-read assemblers can miss small ones. It uses the raw Nanopore reads, randomly subsampled to about 100×. Filtlong prefers long reads and could remove the reads of small plasmids.

[Rules](#rules) shows the single Snakemake rules as diagrams.

## Installation

<details>
<summary>📦 Install with Pixi</summary>

On x86-64 Linux or WSL, install Nanobacta and its launcher environment with [Pixi](https://pixi.prefix.dev/latest/installation/). Conda is included.

```bash
git clone https://github.com/magbio/nanobacta.git
cd nanobacta
pixi install --locked
pixi shell            # enter the environment; `nanobacta` is now on PATH
nanobacta --check_dep
nanobacta --help
```

`exit` leaves the environment again. Without entering the shell, prefix each command with `pixi run`:

```bash
pixi run nanobacta --help
pixi run test                                     # run the unit tests
pixi run --manifest-path /path/to/nanobacta/pixi.toml nanobacta --help
```

The last command works from any folder. Relative paths of your reads and results then start from your current folder.

</details>

<details>
<summary>🐍 Install with Conda</summary>

On x86-64 Linux or WSL, with Conda, for example from [Miniforge](https://conda-forge.org/download/):

```bash
git clone https://github.com/magbio/nanobacta.git
cd nanobacta
conda env create -f environment.yaml
conda activate nanobacta
ln -s "$PWD/bin/nanobacta" "$CONDA_PREFIX/bin/nanobacta"
nanobacta --check_dep
nanobacta --help
```

</details>

At the first run, Snakemake installs the assembly tools from the files in [workflow/envs](workflow/envs), and the default Medaka model is downloaded. This can take several minutes and needs internet access. See [`--conda-prefix`](#--conda-prefix-path) to choose the folder of the tools.

If you update from 0.3.0, read the [changelog](CHANGELOG.md) first. It lists all changes, including those that affect the results.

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
- The first read of the Nanopore file has no Illumina name, and the first read of the Illumina files is not longer than 1,000 bp. This finds swapped columns. Names of other machines are accepted without an error.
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

## Settings

Only the reads are required. All other settings have a default, which can be changed with options on the command line or in a settings file.

### Changing the defaults<!-- omit from toc -->

| Aim | Options |
|---|---|
| Use a known genome size | `--genome_size 5m` |
| Keep a fixed number of bases, here 500 Mb, instead of 100× | `--filtlong_args "--min_mean_q 10 --min_length 1000 -p 95 -t 500000000"` |
| Use all raw reads without filtering and trimming | `--read_qc false` |
| Give Flye additional arguments, here three polishing rounds | `--flye_args "-i 3"` |
| Skip the polishing with Medaka | `--long_read_polish false` |
| Use the Medaka model for other basecalling settings | `--medaka_model <name or file>` |
| Assemble plasmids | `--assemble_plasmids true --plassembler_db /path/to/plassembler_db` |
| Keep contigs of the control strand (DCS) | `--clean_assemblies false` |
| Keep all contigs | `--clean_assemblies false --min_cov 0` |
| Remove contigs shorter than 1000 bp | `--min_len 1000` |
| Wait before and after each step, for network storage | `filesystem_delay: 1` in the [defaults of this computer](#defaults-of-this-computer) |

The value of an `--..._args` option replaces the default arguments of this tool, so repeat those that you want to keep.

Without `--plassembler_db`, the Plassembler database is downloaded for each run. [config/README.md](config/README.md#plasmids) shows how to download it once.

### Genome size and read depth<!-- omit from toc -->

Flye does not perform well at very high read depth. The assembly can become less accurate and takes longer, and Flye sometimes stops with the error `No disjointigs were assembled`. In tests with bacterial genomes, more than about 100× brought no benefit ([Wick 2023](https://rrwick.github.io/2023/11/06/accuracy-vs-depth-update.html), [Wick 2026](https://rrwick.github.io/2026/02/05/read_qc_testing.html)). If a sample was sequenced much more deeply, for example at 300×, downsampling therefore often gives a better Flye assembly. Nanobacta does this by default and keeps the best reads up to 100×.

This selection needs the genome size. The size of each sample is taken from the first of these sources that gives one:

1. the column `genome_size` of the [sample sheet](#sample-sheet)
2. the option `--genome_size`, for example `--genome_size 5m`, `4.8m` or `5000000`
3. an estimate with LRGE, from the overlaps between the raw reads of the sample

The size that was used is saved in `2_results_per_sample/<sample>/1_quality_ont_reads/genome_size.txt`. Samples with less than 100× depth keep all reads that pass the quality filters.

### Selected options<!-- omit from toc -->

#### `--skip-check-sheet`<!-- omit from toc -->

Does not open the read files before the run. This can save time on slow network storage, if the same sheet was already checked. The columns, sample names, data types and genome sizes are always checked.

#### `--conda-prefix PATH`<!-- omit from toc -->

The folder in which Snakemake installs the tools. The default is `condaenvs/` in the Nanobacta folder.

- The tools are installed once and reused by all runs that use the same folder.
- On shared systems, choose a folder with enough space.
- Nanobacta saves the folder as `conda_prefix` in the [defaults of this computer](#defaults-of-this-computer) and uses it for the next runs.

Example:

```bash
nanobacta -l reads.fastq.gz -o results --conda-prefix /scratch/$USER/nanobacta_envs
```

#### `--snakemake-args "..."`<!-- omit from toc -->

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

#### `-X`<!-- omit from toc -->

Writes the configuration and shows the planned steps without starting the analysis. Nanobacta then prints the Snakemake command that starts it. Without `-X`, the analysis starts directly.

```bash
nanobacta -i sample_sheet.csv -o results -X
```

### Settings file<!-- omit from toc -->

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

### Defaults of this computer<!-- omit from toc -->

The file `~/.nanobacta/config/defaults.yaml` contains two settings that depend on the computer and not on the samples. Nanobacta creates it when the command is used for the first time, and reads and checks it at each run:

```yaml
filesystem_delay: 0
conda_prefix: null
```

`conda_prefix` is the folder in which the tools are installed, as a full path. With `null`, it is `condaenvs/` in the Nanobacta folder. You can change it in the file, or with the option [`--conda-prefix`](#--conda-prefix-path), which saves the folder here.

`filesystem_delay` is the number of seconds that each step waits before and after its commands. Some network storage needs it, because the clocks differ by parts of a second. The result of a very fast step then seems to be older than its input, and Snakemake stops with a message such as:

```text
Output ... has older modification time (...) than input ... (...). This could indicate a clock skew problem in your network
```

The results of the finished steps are not affected. Set `filesystem_delay` to `1` in the file, and repeat the command with `-w` to continue the run. If the message appears again, use a higher value. Decimals such as `0.5` are possible.

- The file can only contain these two settings. Values in a file given with `--config-file` replace them.
- To use another file, set the environment variable `NANOBACTA_DEFAULTS` to its path. `nanobacta --help` shows which file is used.

## Results

The main results of all samples are in `3_results_all_samples/`. Most users only need this folder:

```text
results/
├── 3_results_all_samples/
│   ├── 0_final_assembly/<sample>.fasta   Final assembly of each sample
│   ├── nanobacta_summary.xlsx            All tables of this folder in one Excel file, one sheet per table
│   ├── assembly_status.tsv               Start here: status, warnings and key values, one row per sample
│   ├── assemblies_stats.tsv              Assembly statistics, one row per sample
│   ├── coverage_per_contig.tsv           Contigs of the final assemblies, one row per contig
│   ├── ont_reads_stats.tsv               Statistics of the raw Nanopore reads, one row per sample
│   ├── samples_for_autocycler.csv        Samples with an issue, as a sample sheet for autocycler-smk
│   ├── medaka_summary.tsv                Corrections of Medaka, one row per sample
│   ├── medaka_changes.tsv                Corrections of Medaka, one row per changed region
│   ├── plasmids/<sample>_plasmids.fasta  Plasmids from Plassembler (optional)
│   ├── plasmid_summary.tsv               Table of these plasmids (optional)
│   ├── coverage_qualimap.pdf             Qualimap comparison of the samples (optional)
│   └── versions/                         Versions of the tools, and the Medaka model
├── 2_results_per_sample/<sample>/        Files of each step, with their logs
├── 1_input_samples/                      Sample sheet of the run, with full paths
├── config.yaml                           Settings of the run
└── <time>_nanobacta.log                  Messages of the nanobacta command
```

`nanobacta_summary.xlsx` contains the same tables as the `.tsv` files. Each sheet has the name of its table, and the first one is `assembly_status`. Tables of steps that are switched off are left out. Sample names such as `001` stay as they are.

### Status of the assemblies: `assembly_status.tsv`<!-- omit from toc -->

This table shows which samples need attention. Columns with the same name have the same meaning in `quality_summary.tsv` of autocycler-smk, except `read_n50_bp`, which describes the prepared reads there.

| Column | Meaning |
|---|---|
| `status`, `warnings` | `OK`, `WARNING` or `ISSUE`, and the reasons. See [Data interpretation](#data-interpretation) |
| `genome_size_bp` | Given genome size, or the estimate of LRGE |
| `assembly_bp`, `contigs` | Length and number of contigs of the final assembly |
| `chromosome_pct` | Length of the longest contig in % of the genome size. The estimated genome size can be about 10% too low, so values slightly above 100 are normal |
| `chromosome_circular` | `yes` if the longest contig is a closed circle. See [Closed contigs](#closed-contigs) |
| `circular_contigs` | Number of contigs in the final assembly that are a closed circle |
| `mean_coverage_x` | Mean read depth over all contigs before the assembly filter |
| `read_n50_bp` | N50 of the raw Nanopore reads |
| `flye_run` | `1` if the first assembly of Flye was used, `2` if it had a gap and the second one was better |
| `gaps` | Number of places where the reads show a gap in the assembly of Flye. They are described in `warnings` |
| `contigs_removed` | Number of contigs that the assembly filter removed |
| `medaka_changes` | Number of corrections by Medaka. See [`medaka_summary.tsv`](#corrections-of-medaka-medaka_summarytsv-and-medaka_changestsv) |
| `medaka_warning` | `yes` if Medaka made large or clustered changes |
| `nanopore` | Raw Nanopore reads of the sample |

`NA` means that the value was not calculated, for example because the step is switched off.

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
| `circ.` | `Y` if the contig is a closed circle, otherwise `N`. See [Closed contigs](#closed-contigs) |

The read depth in all tables comes from the Nanopore reads that were used for the assembly. It is therefore usually close to 100× or lower, even if the sample was sequenced more deeply.

### Nanopore reads: `ont_reads_stats.tsv`<!-- omit from toc -->

Number of reads and bases, read N50, longest and shortest read, and mean and median of read length and quality. The values describe the raw reads, before filtering.

### Corrections of Medaka: `medaka_summary.tsv` and `medaka_changes.tsv`<!-- omit from toc -->

`medaka_summary.tsv` has one row per sample, also for samples without corrections:

| Column | Meaning |
|---|---|
| `substitutions`, `insertions`, `deletions` | Number of corrections of each type. An insertion or deletion of several bases counts once |
| `largest_indel_bp` | Length of the longest insertion or deletion |
| `left_out_bp` | Total length of the large insertions that were left out of the assembly. They are included in `insertions` and `largest_indel_bp` |
| `changed_regions` | Number of regions with corrections. Corrections with at most 100 unchanged bases between them belong to the same region |
| `warning_regions` | Number of regions with a warning. See [Data interpretation](#data-interpretation) |

`medaka_changes.tsv` lists each region with its contig and position in the assembly before Medaka. `replaced_bp` is the length of a sequence that differs so much that single corrections cannot be counted. Both tables contain only the contigs of the final assembly, and no corrections by short reads. They are only available with long-read polishing.

### Optional results<!-- omit from toc -->

- **Plasmids** (`--assemble_plasmids true`): the plasmids from Plassembler are separate files and are not added to the final assembly. The final assembly can contain the same plasmids, if Flye also assembled them. To get one file per sample, see [Combine the assembly with the plasmids](#combine-the-assembly-with-the-plasmids). Samples without plasmids have an empty FASTA file and no row in `plasmid_summary.tsv`. If no sample has plasmids, the table is empty.
- **Qualimap** (`--use_qualimap true`): the report of each sample is in `2_results_per_sample/<sample>/4_quality_ont_assembly/qualimap/`. The comparison `coverage_qualimap.pdf` needs at least two samples.

### Files of each step: `2_results_per_sample/<sample>/`<!-- omit from toc -->

The folders are listed in the order of the steps, which differs from their numbers:

| Folder | Main files |
|---|---|
| `1_quality_ont_reads/` | `trimmed.fastq.gz`: reads that were used for the assembly<br>`genome_size.txt`: genome size that was used to select them<br>`fastp.html`: report of the Illumina reads (hybrid only) |
| `2_flye_assembly_ont/` | `flye_assembly.fasta`: assembly before polishing<br>`assembly_graph.gfa`: assembly graph, for example for Bandage<br>`assembly_info.txt`: contig table of Flye<br>`assembly_gaps.tsv`: gaps that remain in this assembly<br>`circular_contigs.tsv`: contigs that are a closed circle<br>`flye_runs.tsv`: comparison of the Flye runs<br>`run_1/`, `run_2/`: complete output of each run. The second one only exists if it was needed |
| `4_genome_rotation/` | `<sample>.fasta`: assembly after Dnaapler<br>`<sample>.reorientation_summary.tsv`: gene and position of the new start |
| `3_polished_assembly/` | `assembly_medaka.fasta`, and for hybrid samples `assembly_polypolish.fasta` and `assembly_pypolca.fasta`: assembly after each polisher<br>`medaka_changes.tsv`: regions that Medaka changed |
| `4_quality_ont_assembly/` | Read depth of the sample |
| `4_genome_clean/` | `<sample>_dcs.fasta`: contigs that were removed as control strand (DCS)<br>`<sample>_highcov.fasta`: assembly after all filters |
| `plasmids/` | Complete output of Plassembler (optional) |

If a step fails, its log file (`.log`) in these folders shows the reason. The reads after Rasusa and Filtlong are deleted when they are no longer needed. If adapter trimming is switched off, the output of the last read step is kept instead of `trimmed.fastq.gz`.

## Data interpretation

### Status of an assembly<!-- omit from toc -->

The columns `status` and `warnings` of `assembly_status.tsv` show whether an assembly needs attention:

| Status | Meaning | What to do |
|---|---|---|
| `OK` | No problem was found | |
| `WARNING` | The assembly can be used, but one point should be checked | Read the message in `warnings` |
| `ISSUE` | Sequence is probably missing or wrong | Assemble the sample again, see [Samples with an issue](#samples-with-an-issue) |

These samples are also listed at the end of the run, for example:

```text
Samples that need attention:
  ISSUE sample1: Potential structural error: about 2590 bp are missing between the end and the start of contig_1 (100 of 100 reads)
  WARNING sample2: Chromosome not closed: the reads do not connect the end and the start of contig_1, the longest contig (1204512 bp)
```

### Warnings and issues<!-- omit from toc -->

The checks need no reference genome. Only contigs of the final assembly are reported.

| Status | Message | How it is detected | Script |
|---|---|---|---|
| `ISSUE` | `bp are missing between the end and the start` | Most reads contain 50 bp or more that the contig lacks, at most 500 bp from the point where Flye closed the circle | [find_assembly_gaps.py](workflow/scripts/find_assembly_gaps.py) |
| `ISSUE` | `bp too much at the end or the start` | Most reads lack 50 bp or more of the contig at this point | [find_assembly_gaps.py](workflow/scripts/find_assembly_gaps.py) |
| `ISSUE` | `bp are missing in` or `bp too much in` | The same, at any other place of the contig | [find_assembly_gaps.py](workflow/scripts/find_assembly_gaps.py) |
| `ISSUE` | `wrong join` | Most reads stop fitting to the contig at the same place | [find_assembly_gaps.py](workflow/scripts/find_assembly_gaps.py) |
| `ISSUE` | `Medaka inserted` | Medaka added 50 bp or more at one place. This sequence is left out | [medaka_changes.py](workflow/scripts/medaka_changes.py) |
| `ISSUE` | `No contig is left` | The assembly filter removed all contigs | [assembly_status.py](workflow/scripts/assembly_status.py) |
| `WARNING` | `Chromosome not closed` | The longest contig is not a closed circle | [find_assembly_gaps.py](workflow/scripts/find_assembly_gaps.py) |
| `WARNING` | `contains the same … bp about 2.0 times` | At least half of the contig is found again in the same contig | [assembly_status.py](workflow/scripts/assembly_status.py) |
| `WARNING` | `is also contained in` | At least 90% of the contig is found in another contig, except the chromosome | [assembly_status.py](workflow/scripts/assembly_status.py) |
| `WARNING` | `is a copy of a part of the chromosome` | At least 90% of the contig is found in the chromosome with at least 99% identity, and the contig is not circular | [assembly_status.py](workflow/scripts/assembly_status.py) |
| `WARNING` | `large or clustered Medaka changes` | Medaka deleted or replaced 50 bp or more at once, or made at least 10 changes close together | [medaka_changes.py](workflow/scripts/medaka_changes.py) |

"Most reads" means at least half of the reads at this place, and at least 5. The sections below describe each check. `assembly_status.py` collects the results of all checks and writes the status and the messages.

`OK` does not prove that a genome is complete. Nanobacta does not notice small plasmids that Flye did not assemble, single wrong bases, or contigs of another organism.

### How gaps and wrong joins are detected<!-- omit from toc -->

The first four issues in the table all come from one check: Nanobacta aligns the reads back to the Flye assembly and looks for places where many reads disagree with it in the same way.

Flye joins the two ends of a contig into a circle. It can lose a few kilobases at this point, and still reports the contig as circular. The reads contain the missing sequence:

1. The two halves of each contig are swapped. The original end and start then meet in the middle, and reads can align across this point:

   ```text
   Contig of Flye:    start [ A  B  C  D ] end
   Halves swapped:          [ C  D | A  B ]       | = point where Flye closed the circle
   Read:                      C  D xxx A  B       xxx = sequence that Flye lost
   ```

2. minimap2 aligns the reads that Flye used to these contigs. Unclear alignments (mapping quality below 20) are ignored.
3. `find_assembly_gaps.py` looks for reads that do not agree with the contig:

   | Alignment of the read | Result |
   |---|---|
   | The read has 50 bp or more in addition | Sequence is missing in the contig |
   | The read lacks 50 bp or more | The contig has too much sequence |
   | The alignment stops, although at least 500 bp of the read and of the contig follow | Wrong join, or a gap of unknown size between the end and the start |

4. Differences at most 200 bp apart count as one place. Reads that align at least 500 bp on both sides without a difference agree with the contig. The place is reported if at least 5 reads disagree, and if they are at least half of all reads that agree or disagree. The message gives the numbers, for example `(100 of 100 reads)`.
5. If a place is found, Flye runs again with the best 80% of the bases, usually 80× instead of 100×. With other reads, Flye usually closes the circle correctly.
6. [select_flye_run.py](workflow/scripts/select_flye_run.py) uses the second assembly if it has fewer gaps, at least as many circular contigs, and a longest contig with at least 90% of the length in the first run. Then `flye_run` is `2`.

The remaining gaps are listed in `assembly_gaps.tsv` of the sample.

### Closed contigs<!-- omit from toc -->

For `Chromosome not closed`, `find_assembly_gaps.py` checks whether the end and the start of a contig belong together:

- **Flye reports a circle:** the contig is closed if there is no gap between its end and its start.
- **Flye does not report a circle:** the contig is closed if at least 5 reads align across its end and its start without a gap.

Only closed contigs are rotated to *dnaA* or *repA*. `circular_contigs.tsv` lists all contigs of the sample.

`Chromosome not closed` is only given for the longest contig, because other contigs can be linear plasmids or fragments. It is not given if a gap at this point is already an issue. The chromosome is then probably not complete. Check `contigs`, `chromosome_pct` and `assembly_graph.gfa`. Longer or more reads can help. Ignore the warning for species with a linear chromosome.

### Plasmids with several copies<!-- omit from toc -->

Flye sometimes assembles a small plasmid as two or more copies in a row, or puts parts of it into another contig. The reads fit to such a contig, so it is not found as a gap. minimap2 therefore aligns the contigs of the final assembly with each other, and `assembly_status.py` evaluates the matches:

- **Several copies:** at least half of the contig is found again in the same contig. The message gives the size of one copy, which is probably the true size of the plasmid.
- **Part of another contig:** at least 90% of the contig is found in another contig. Matches to the chromosome are not reported here, because they can be real.

Nanobacta does not change these contigs. To correct a plasmid, repeat the command with `-w --assemble_plasmids true`. The finished steps are kept, and the plasmids are in `plasmids/<sample>_plasmids.fasta`. Some plasmids really exist as two joined copies, so compare the results if the size is important.

### Extra copies of a part of the chromosome<!-- omit from toc -->

Flye sometimes leaves a second copy of a part of the chromosome as an extra contig. One possible cause is a read that contains both strands of the same DNA molecule one after the other. The chromosome itself can still be complete and correct.

`assembly_status.py` uses the same matches between the contigs as for the plasmids. It reports a contig if at least 90% of it is found in the chromosome, with at least 99% identity, and if it is not circular. A circular contig can be a real plasmid, so it is not reported. The longest contig counts as the chromosome.

The message shows the read depth of the contig and of the chromosome:

- **Clearly lower than the chromosome:** the sequence exists only once in the genome, and the two copies share its reads. The contig can be removed.
- **Similar to the chromosome or higher:** the genome can really contain the sequence several times. Check the contig before you remove it.

Nanobacta does not remove these contigs.

### Combine the assembly with the plasmids<!-- omit from toc -->

The script [combine_plasmids.py](scripts/combine_plasmids.py) combines the final assemblies with the plasmids of Plassembler. It is not part of the workflow. It needs only Python, and a run with `--assemble_plasmids true`:

```bash
python scripts/combine_plasmids.py /path/to/results
```

Flye and Medaka are usually more accurate for large plasmids, and Plassembler for small ones:

1. Contigs of the final assembly from 50 kb are kept (`--min-size`), unless they consist of several copies of a plasmid of Plassembler.
2. A plasmid of Plassembler is added if these contigs do not contain it.
3. Each other contig of the final assembly is removed if the added plasmids contain it. This replaces a plasmid that Flye assembled as several copies. If Plassembler did not find the plasmid, the contig is kept, so check the samples with a warning.

The new files are in `3_results_all_samples/combined_assemblies/`. The table `combined_contigs.tsv` shows for each contig whether it was used, and why. The plasmids of Plassembler are not polished with Medaka.

### Changes of Medaka<!-- omit from toc -->

`medaka_changes.py` compares the assembly before and after Medaka. Changes with at most 100 unchanged bases between them belong to the same region.

- **Insertions of 50 bp or more** are left out, and the sample gets an issue. Medaka tries to fill gaps, but the added sequence could be wrong (see [Medaka issue 572](https://github.com/nanoporetech/medaka/issues/572)). A missing block is easier to recognise than a wrong one.
- **Other large changes, or at least 10 changes in a region,** stay in the assembly, and the sample gets a warning. Check these regions in `medaka_changes.tsv`.

### Samples with an issue<!-- omit from toc -->

If a gap remains in both assemblies of Flye, Nanobacta does not fill it. A contig with a gap between its end and its start is not rotated, and `circ.` is `N`. The rotation would move the gap into the contig, where it is easily missed.

The file `samples_for_autocycler.csv` lists all samples with an issue. It is a sample sheet for [autocycler-smk](https://github.com/magbio/autocycler-smk), which combines the assemblies of several assemblers:

```bash
autocycler-smk -i results/3_results_all_samples/samples_for_autocycler.csv
```

## Running Snakemake directly

The workflow also runs without the `nanobacta` command. Copy the folder [config](config) to your working folder, edit `config/config.yaml` and `config/samples.csv`, and start Snakemake there:

```bash
snakemake -s /path/to/nanobacta/workflow/Snakefile --cores 16 --use-conda
```

The settings are described in [config/README.md](config/README.md).

### Rules<!-- omit from toc -->

The Snakemake rules with the default settings, drawn with [Snakevision](https://github.com/OpenOmics/snakevision). `reduce_long_reads` and the second Flye run are only needed if the first assembly has a gap. The optional rules for plasmids and Qualimap are not shown.

<table>
  <tr>
    <th>Long reads only</th>
    <th>Hybrid</th>
  </tr>
  <tr>
    <td valign="top"><a href="misc/snakevision_long_reads.svg"><img src="misc/snakevision_long_reads.png" alt="Rules for a sample with long reads only" width="400"></a></td>
    <td valign="top"><a href="misc/snakevision_hybrid.svg"><img src="misc/snakevision_hybrid.png" alt="Rules for a hybrid sample" width="400"></a></td>
  </tr>
</table>

## Full command-line help

```text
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
                                It is saved in the Nanobacta defaults for the next runs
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
- openpyxl (https://openpyxl.readthedocs.io/)
- snakemake (https://snakemake.readthedocs.io/en/stable/)
- snakevision (https://github.com/OpenOmics/snakevision)

### Related workflows<!-- omit from toc -->

Many other workflows also use Flye to assemble bacterial genomes from Nanopore reads. Nanobacta is developed independently of them. This list shows only some examples and is not complete:

- BacFlux (https://github.com/iLivius/BacFlux)
- BOAP (https://github.com/MBiggel/boap)
- clinopore-nf (https://github.com/HughCottingham/clinopore-nf)
- Dragonflye (https://github.com/rpetit3/dragonflye)
- Hybracter (https://github.com/gbouras13/hybracter)
- LARRI (https://github.com/rki-mf1/LARRI)
- MGAP (https://github.com/gene2dis/mgap)
- microPIPE (https://github.com/BeatsonLab-MicrobialGenomics/micropipe)
- rotary (https://github.com/rotary-genomics/rotary)
- wf-bacterial-genomes (https://github.com/epi2me-labs/wf-bacterial-genomes)

## License

[BSD 3-Clause License](https://opensource.org/license/bsd-3-clause/)  
Copyright © 2022-present Mostafa Abdel-Glil
