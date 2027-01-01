# Testing Nanobacta

The tests need the Conda or Pixi environment of Nanobacta (see [Installation](README.md#installation)). Run them from the root of the repository.

## Unit tests

```bash
python -B -m unittest discover -s tests -v
```

With Pixi, use `pixi run test`. The tests take about two minutes. Most of them only plan a run and start no analysis.

| Test file | What it checks |
|---|---|
| `tests/test_launcher.py` | The `nanobacta` command: options, sample sheets with missing or additional parts, settings files, error messages, and the configuration that it writes. |
| `tests/test_sample_sheet.py` | The quick check of the read files: compression, FASTQ format, read types and pairs. |
| `tests/test_combine_plasmids.py` | The script `scripts/combine_plasmids.py`: which contigs are kept, added and replaced. |
| `tests/test_workflow.py` | The jobs and commands that Snakemake plans for different settings, the search for gaps in the Flye assemblies, the check and summary of the Medaka results, the Excel file, and the contig filter with control strand (DCS), low-coverage and short contigs. |

The tests of the gaps, the Medaka results, the Excel file and the contig filter run the real tools, but not Flye and Medaka. They install the Conda environments that they need in `condaenvs/` if they do not exist yet. Set `NANOBACTA_CONDA_PREFIX` to use another folder.

## Small test case

The folder `.test/` contains simulated ONT and Illumina reads of a circular 60 kb genome, together with reads of the ONT control strand DCS. This runs the complete hybrid workflow, except plasmid assembly:

```bash
snakemake --cores 4 --use-conda --conda-prefix "$PWD/condaenvs" --directory .test
```

It takes about two minutes, plus the time to install the tools at the first run. The table `.test/results/3_results_all_samples/assemblies_stats.tsv` should list one contig of 60,000 bp.

## Diagram of the rules

After changes to the rules, draw the two diagrams in `misc/` again. The Pixi environment `figures` contains the tools:

```bash
bash misc/draw_rules.sh
```
