# Changelog

All notable changes to Nanobacta are documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [0.4.1] - 2027-01-02

Adds one warning. The assemblies and all other results are the same as with 0.4.0.

### Added

- A warning shows if a contig is only a copy of a part of the chromosome and is not circular. Flye sometimes leaves such a contig, and 0.4.0 reported these samples as `OK`. See [Extra copies of a part of the chromosome](README.md#extra-copies-of-a-part-of-the-chromosome).

## [0.4.0] - 2027-01-01

Checks the assemblies for gaps and reports their status, selects the reads by genome size, accepts simpler sample sheets and uncompressed reads, reads its settings from a file, corrects several errors and updates the tools. The `nanobacta` command, the tables (`.tsv`) and the final assemblies keep their names. The results can differ from 0.3.0, so use the same version for all samples of a study.

### Fixed

- Some assemblies contained a wrong block of a few kilobases. Flye can lose sequence where it closes a circular contig, and after the rotation Medaka filled this gap with wrong bases. Nanobacta now compares the reads with the assembly of Flye. If they show a gap, Flye runs again with 80% of the reads, and the better assembly is used. See [Data interpretation](README.md#data-interpretation).
- Medaka sometimes adds a large block of wrong sequence where Flye lost a piece of the genome. Nanobacta no longer accepts insertions of 50 bp or more from Medaka, and reports the place as an issue instead. Smaller corrections are still used.
- A contig with a gap between its end and its start is no longer rotated or reported as circular.
- A complete circle that Flye reports as not circular is now rotated and reported as circular, if the reads connect its end and its start.
- On network storage, runs could stop with the message "Output ... has older modification time than input". With the new setting `filesystem_delay: 1`, each step waits one second before and after its commands. It is set for each computer in the file `~/.nanobacta/config/defaults.yaml`, which Nanobacta creates. The default is 0. See [Defaults of this computer](README.md#defaults-of-this-computer).
- Polypolish ran one round more than needed with the default setting. Its result was correct.
- The short reads were trimmed with an example adapter sequence instead of the real one. fastp now detects the adapters itself.
- `--use_qualimap true` had no effect for a single sample.
- Contigs of the control strand (DCS) were kept if their FASTA header contained a description, which was possible without long-read polishing.
- `coverage_per_contig.tsv` listed contigs that `--min_len` had removed from the assembly.
- `assemblies_stats.tsv` could contain meaningless read quality columns (`Q30(%)`, `AvgQual`), depending on the SeqKit version.
- A contig whose coverage is exactly `--min_cov` is now kept, as described in the help.
- Everything after an unexpected argument was ignored without a message. It now stops the command.
- Tool arguments with special characters such as `:` or `#` damaged `config.yaml`.
- A relative path for `--plassembler_db` was not found.
- The names in sample sheets were not checked, although the README describes the rules.
- A wrong sample sheet left an output folder behind, so that the corrected command needed `-w`.
- The log files of Qualimap stayed empty.

### Changed

- **Read depth:** Filtlong keeps the best reads up to 100x the genome size. Before, it kept 400 Mb for every genome.
- **Order of the read steps:** Rasusa (optional), Filtlong, Porechop_ABI. Before, Porechop_ABI ran first. It now has fewer reads to process. The reads for the assembly are in `trimmed.fastq.gz` instead of `filtered.fastq.gz`, and the files of the earlier read steps are deleted when they are no longer needed.
- **Flye** runs with its default number of polishing rounds. Before, the default was `-i 3`. Its output is in `2_flye_assembly_ont/run_1/` instead of `2_flye_assembly_ont/flye/`.
- **Plassembler** uses the raw Nanopore reads, randomly subsampled to 100x with Rasusa, also for hybrid samples.
- **Sample sheets** need the Illumina columns only for hybrid samples, and may contain relative paths. The order of the columns, capital letters, additional columns, empty rows and missing cells at the end of a row do not matter. CSV files may use semicolons, and any sheet name is accepted in Excel files. The format is detected, so `-f` is no longer needed and is ignored.
- **Errors in the sample sheet** are listed together, with line numbers, the columns that were found and the columns that are needed.
- **Read files** can be compressed with gzip or uncompressed. The check before the run also finds swapped Nanopore and Illumina files, the same file for R1 and R2, and names that do not fit the compression. It is much faster: 1 instead of 17 seconds for 900 files.
- **Excel:** `nanobacta_summary.xlsx` contains all tables of the results, one sheet per table. Sample names such as `001` stay as they are. It replaces the separate Excel files `ont_reads_stats.xlsx`, `assemblies_stats.xlsx` and `coverage_per_contig.xlsx`. The `.tsv` files keep their names.
- **Folder of the tools:** the folder given with `--conda-prefix` is saved in `~/.nanobacta/config/defaults.yaml` instead of `~/.config/nanobacta/config`. A folder that an earlier version saved is taken over. See [Defaults of this computer](README.md#defaults-of-this-computer).
- The analysis starts directly, without a separate dry run before it. `-X` still shows the planned steps.
- **DCS filter:** a contig is removed if at least half of it is DCS. Before, every contig up to 5 kb with any match to DCS was removed. The new rule also finds contigs with several DCS copies, and keeps small plasmids that only contain a short similar region.
- `--clean_assemblies` only controls the DCS filter. `--min_cov` and `--min_len` always apply. Before, `--clean_assemblies false` switched them off as well. Use `--clean_assemblies false --min_cov 0` to keep all contigs.
- **Tool versions:** Flye 2.9.7, Medaka 2.3.0 (CPU version), Filtlong 0.3.1, Rasusa 5.1.1, Dnaapler 1.4.0, fastp 1.4.0, Polypolish 0.7.1, Pypolca 0.5.0, Plassembler 1.9.0, minimap2 2.31, samtools 1.25, BamToCov 2.11.0, Qualimap 2.3, bwa 0.7.19, SeqKit 2.14.0, csvtk 0.39.0, Porechop_ABI 0.5.1 and nanoq 0.10.0.
- **Rasusa arguments:** `-O g` is no longer valid in `--rasusa_args`. The genome size `-g` is added automatically, and a fixed seed makes the selection repeatable.
- **New address:** the repository moved from GitLab to https://github.com/magbio/nanobacta.
- **Installation:** `environment.yaml` installs Snakemake and csvtk. The copies of csvtk and SeqKit in `bin/` were removed. An existing Conda installation of Nanobacta needs csvtk for sample sheets in Excel format: `conda install -c conda-forge -c bioconda csvtk`.
- Snakemake 7.32.4 or newer is required. Snakemake 9 is supported.
- Plassembler uses the short reads after trimming with fastp, because its own read QC is switched off.
- Each tool has its own rule and log file, and single-threaded tools no longer reserve 16 threads.
- fastp runs from its own Conda environment. Hybrid runs no longer download a Snakemake wrapper from the internet.
- The Medaka model is downloaded once, before the samples are polished.

### Added

- `assembly_status.tsv` shows the status, the warnings and the key values of each sample, for example the genome size, the chromosome in % of it, the closed contigs and the corrections of Medaka. Samples with a problem are also listed at the end of the run.
- A warning shows if the chromosome is not a closed circle.
- A warning shows if a plasmid was assembled as several copies in a row, or is part of another contig. See [Plasmids with several copies](README.md#plasmids-with-several-copies).
- The script `scripts/combine_plasmids.py` combines the final assemblies with the plasmids of Plassembler. It is not part of the workflow. See [Combine the assembly with the plasmids](README.md#combine-the-assembly-with-the-plasmids).
- `samples_for_autocycler.csv` lists the samples whose gap remains, as a sample sheet for autocycler-smk.
- `medaka_changes.tsv` lists the regions that Medaka changed in all samples, and `medaka_summary.tsv` counts the corrections of each sample.
- `--config-file` reads the samples and all settings from a YAML file, which is checked with a schema. Options on the command line replace its values.
- `--genome_size` and the optional column `genome_size` of the sample sheet set the genome size, for example `5m`. Without them, LRGE estimates the size of each sample from the raw reads.
- Installation with Pixi (`pixi.toml`, `pixi.lock`).
- Diagrams of the rules for long-read and hybrid samples, drawn with Snakevision.
- Paths with spaces are rejected at the start, because Flye does not accept them.
- The settings are checked before the run. Unknown names and values outside their limits stop it with a message. A `config.yaml` written by an earlier version is therefore not accepted: repeat the `nanobacta` command to write a new one.
- The versions of fastp, Dnaapler, minimap2 and the name of the Medaka model are saved with the results.
- The workflow also runs directly with Snakemake, see `config/README.md`.
- Unit tests, a small simulated test case and a GitHub Actions workflow that runs them.
- Changelog, testing guide, citation file and settings for the Snakemake workflow catalog.

### Settings of 0.3.0

These options come closest to the read depth and Flye settings of 0.3.0. The tool versions and the order of the read steps still differ:

```bash
--flye_args "-i 3" --filtlong_args "--min_mean_q 10 -t 400000000 --min_length 1000 -p 95"
```

### Removed

- Racon and its options `--use_racon` and `--racon_iteration`. Medaka is the only long-read polisher, and `--long_read_polish false` switches it off.
- Unused rules, scripts and environments for MLST, scaffolding and variant calling. They were not part of the workflow, and remain available in version 0.3.0.

## [0.3.0] - 2026-04-09

- Apptainer/Singularity image with all tools.
- `--conda-prefix` sets the folder for the Conda environments and is remembered for the next runs.
- Read names that are duplicated by Porechop_abi are made unique.
- Updates of Flye and Plassembler.

## [0.2.0] - 2025-01-06

- Genome reorientation runs before polishing.
- Porechop_abi for adapter trimming, Rasusa for read subsampling, and Medaka 2.
- Plassembler also runs for samples without short reads.
- Qualimap is optional.

## [0.1.0] - 2024-09-03

First version.
