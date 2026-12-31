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
| `tests/test_workflow.py` | The jobs and commands that Snakemake plans for different settings, and the contig filter with control strand (DCS), low-coverage and short contigs. |

The contig filter test runs SeqKit and minimap2. It installs their Conda environments in `condaenvs/` if they do not exist yet. Set `NANOBACTA_CONDA_PREFIX` to use another folder.

## Small test case

The folder `.test/` contains simulated ONT and Illumina reads of a circular 60 kb genome, together with reads of the ONT control strand DCS. This runs the complete hybrid workflow, except plasmid assembly:

```bash
snakemake --cores 4 --use-conda --conda-prefix "$PWD/condaenvs" --directory .test
```

It takes about two minutes, plus the time to install the tools at the first run. The table `.test/results/3_results_all_samples/assemblies_stats.tsv` should list one contig of 60,000 bp.

## Diagram of the rules

After changes to the rules, draw `misc/snakevision.svg` and `misc/snakevision.png` again. The Pixi environment `figures` contains the tools:

```bash
pixi run snakemake --directory .test --config assemble_plasmids=True use_qualimap=True polypolish_iteration=1 --rulegraph dot > rulegraph.dot
pixi run -e figures snakevision --skip-rules all sample_list $(grep -oE '[a-z0-9]+_version' rulegraph.dot) \
  --output misc/snakevision.svg rulegraph.dot
pixi run -e figures rsvg-convert -w 1050 --background-color white misc/snakevision.svg -o misc/snakevision.png
```
