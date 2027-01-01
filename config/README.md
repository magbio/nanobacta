# Configuration

The files in this folder are a starting point for `nanobacta --config-file` ([Settings file](../README.md#settings-file)), and for [running Snakemake directly](../README.md#running-snakemake-directly). They are not needed if you give all settings as options.

| File | Purpose |
|---|---|
| `config.yaml` | Settings of the workflow, with the default values |
| `samples.csv` | Example sample sheet. Replace its rows with your samples |

If you run Snakemake directly, it looks for `config/config.yaml` in the folder in which it runs. Use `--configfile` for a file elsewhere. A settings file only needs the values that differ from the defaults. Unknown names and values outside their limits stop the run with a message.

To change single settings on the command line, write `True` and `False` with a capital letter, for example `--config use_qualimap=True`.

## Sample sheet

A CSV file with one row per sample.

| Column | Content |
|---|---|
| `sample` | Unique sample name |
| `data_type` | `nanopore` or `hybrid`. All samples of a run must have the same type |
| `nanopore` | Long reads, FASTQ, compressed with gzip (`.gz`) or uncompressed |
| `illumina_read1`, `illumina_read2` | Paired short reads. Only needed for `hybrid` samples |
| `genome_size` | Optional. Number of bases, for example `5000000` or `5m`. Estimated if empty |

With the `nanobacta` command, relative paths are searched from the current folder, and then from the folder of the sheet. If you run Snakemake directly, they start from the folder in which Snakemake runs.

## Settings

The last column shows the matching option of the `nanobacta` command.

| Setting | Default | Description | Option |
|---|---|---|---|
| `working_dir` | `results` | Folder for the results | `-o` |
| `samples` | `config/samples.csv` | Sample sheet | `-i` |

### Modules

| Setting | Default | Description | Option |
|---|---|---|---|
| `READ_QUALITY` | `true` | Read statistics, and the read QC steps below | `--read_qc` |
| `LONG_READ_POLISH` | `true` | Polishing with long reads (Medaka) | `--long_read_polish` |
| `SHORT_READ_POLISH` | `true` | Polishing with short reads (Polypolish, Pypolca). Has no effect on `nanopore` samples | `--short_read_polish` |
| `ROTATION` | `true` | Reorientation of circular contigs with Dnaapler | `--rotate_genome` |
| `assemble_plasmids` | `false` | Plasmid assembly with Plassembler | `--assemble_plasmids` |

### Read QC

| Setting | Default | Description | Option |
|---|---|---|---|
| `genome_size` | `null` | Genome size in bp, for example `5000000`, of samples without a `genome_size` in the sample sheet. With `null`, LRGE estimates it for each sample | `--genome_size` |
| `use_rasusa` | `false` | Random subsampling with Rasusa, before Filtlong | `--subsample_w_rasusa` |
| `use_filtlong` | `true` | Read filtering with Filtlong, up to 100x the genome size | `--use_filtlong` |
| `use_porechop` | `true` | Adapter trimming with Porechop_ABI, after Filtlong | `--use_porechop` |
| `rasusa_args` | `-c 100 -s 1` | Rasusa arguments: read depth and random seed. Also used for the reads of Plassembler. The genome size is added if `-c` is used without `-g` | `--rasusa_args` |
| `filtlong_args` | `--min_mean_q 10 --min_length 1000 -p 95` | Filtlong arguments. The target of 100x is added, unless `-t` sets a number of bases | `--filtlong_args` |
| `porechop_args` | `""` | Porechop_ABI arguments | `--porechop_args` |

### Assembly and polishing

| Setting | Default | Description | Option |
|---|---|---|---|
| `flye_args` | `""` | Flye arguments | `--flye_args` |
| `medaka_model` | `r1041_e82_400bps_bacterial_methylation` | Medaka model name, or path to a model file | `--medaka_model` |
| `use_polypolish` | `true` | Polypolish, before Pypolca | `--use_polypolish` |
| `polypolish_iteration` | `1` | Rounds of Polypolish, at least 1 | `--polypolish_iteration` |
| `pypolca_args` | `""` | Pypolca arguments | `--pypolca_args` |

### Assembly filter and QC

| Setting | Default | Description | Option |
|---|---|---|---|
| `clean_assemblies` | `true` | Remove contigs of the ONT control strand (DCS) | `--clean_assemblies` |
| `coverage_cutoff` | `5` | Remove contigs with a lower mean read coverage. Always applied, `0` keeps all | `--min_cov` |
| `length_cutoff` | `0` | Remove contigs that are shorter than this length in bp. Always applied, `0` keeps all | `--min_len` |
| `use_qualimap` | `false` | Qualimap reports | `--use_qualimap` |
| `qualimap_args` | `--java-mem-size=5G` | Qualimap arguments | `--qualimap_args` |

### Network storage

| Setting | Default | Description |
|---|---|---|
| `filesystem_delay` | `null` | Seconds to wait before and after each step, for example `1` or `0.5`. Needed if the clocks of network storage differ |

This setting has no option. With `null`, the `nanobacta` command reads the value from `~/.nanobacta/config/defaults.yaml`, so that each computer can have its own value. If you run Snakemake directly, `null` means no waiting. See [Defaults of this computer](../README.md#defaults-of-this-computer).

### Options of the nanobacta command

These settings have no effect if you run Snakemake directly. With `null`, the default of the command is used.

| Setting | Default | Description | Option |
|---|---|---|---|
| `threads` | `null` | Number of threads. With `null`, all threads are used | `--threads` |
| `conda_prefix` | `null` | Folder in which the tools are installed. With `null`, the value in `~/.nanobacta/config/defaults.yaml` is used | `--conda-prefix` |
| `snakemake_args` | `null` | Arguments for Snakemake. They replace the default arguments | `--snakemake-args` |

### Plasmids

| Setting | Default | Description | Option |
|---|---|---|---|
| `plassembler_db` | `null` | Folder of the Plassembler database. With `null`, the database is downloaded for the run and deleted afterwards | `--plassembler_db` |
| `plassembler_args` | `""` | Plassembler arguments | `--plassembler_args` |

To download the database once and reuse it:

```bash
conda create -n plassembler -c conda-forge -c bioconda plassembler=1.9.0
conda run -n plassembler plassembler download -d /path/to/plassembler_db
```
