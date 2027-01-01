# Settings, sample sheet and folders shared by all rules.
import csv
import re
from importlib.machinery import SourceFileLoader
from importlib.util import module_from_spec, spec_from_loader
from pathlib import Path

from snakemake.exceptions import WorkflowError
from snakemake.utils import validate

# Checks the settings and fills in the default of each setting that is not given.
validate(config, "../schemas/config.schema.yaml")

# The clocks of network storage can differ by parts of a second. The result of a fast step then seems to
# be older than its input, and Snakemake stops. All steps therefore wait a moment before and after their
# commands. The prefix replaces the one of Snakemake, so the strict mode of Bash has to be repeated.
# The suffix keeps the exit status of the commands.
if config["filesystem_delay"]:
    shell.prefix(f"set -euo pipefail; sleep {config['filesystem_delay']}; ")
    shell.suffix(
        "\njob_status=$?\n"
        'if (( job_status != 0 )); then exit "$job_status"; fi\n'
        f"sleep {config['filesystem_delay']}"
    )


def import_script(name):
    """Import a module from workflow/scripts.

    Snakemake stores files of a workflow deployed from GitHub under names that a plain import
    cannot find, so the module is loaded from its exact path.
    """
    loader = SourceFileLoader(name, str(workflow.source_path(f"../scripts/{name}.py")))
    imported = module_from_spec(spec_from_loader(name, loader))
    loader.exec_module(imported)
    return imported


def has_option(arguments, *options):
    """Return True if one of the options is part of the arguments of a tool."""
    return any(word.startswith(options) for word in arguments.split())


def option(name, value):
    """Return an option of a script with its value, or nothing if there is no value."""
    return [name, value] if value else []


sample_sheet = import_script("sample_sheet")
try:
    SAMPLES = sample_sheet.load_samples(config["samples"])
except sample_sheet.SampleError as error:
    raise WorkflowError(str(error))
HYBRID = all(row["data_type"] == "hybrid" for row in SAMPLES.values())

# Optional steps. A step runs only if its module is switched on as well.
USE_PORECHOP = config["READ_QUALITY"] and config["use_porechop"]
USE_RASUSA = config["READ_QUALITY"] and config["use_rasusa"]
USE_FILTLONG = config["READ_QUALITY"] and config["use_filtlong"]

USE_SHORT_READS = config["SHORT_READ_POLISH"] and HYBRID
USE_POLYPOLISH = USE_SHORT_READS and config["use_polypolish"]

# The genome size is needed for a target depth, unless the tool arguments set the size or the target.
RASUSA_NEEDS_SIZE = has_option(
    config["rasusa_args"], "-c", "--coverage"
) and not has_option(config["rasusa_args"], "-g", "--genome-size")
FILTLONG_NEEDS_SIZE = not has_option(config["filtlong_args"], "-t", "--target_bases")
NEEDS_GENOME_SIZE = (USE_RASUSA and RASUSA_NEEDS_SIZE) or (
    USE_FILTLONG and FILTLONG_NEEDS_SIZE
)
# The sample sheet can give the size of each sample, and genome_size the size of all others.
GENOME_SIZES = {
    name: row["genome_size"] or config["genome_size"] for name, row in SAMPLES.items()
}

RESULTS = config["working_dir"].rstrip("/")
SAMPLE_DIR = f"{RESULTS}/2_results_per_sample/{{sample}}"
ALL_DIR = f"{RESULTS}/3_results_all_samples"
READ_DIR = f"{SAMPLE_DIR}/1_quality_ont_reads"
FLYE_DIR = f"{SAMPLE_DIR}/2_flye_assembly_ont"
POLISH_DIR = f"{SAMPLE_DIR}/3_polished_assembly"
ROTATION_DIR = f"{SAMPLE_DIR}/4_genome_rotation"
CLEAN_DIR = f"{SAMPLE_DIR}/4_genome_clean"
QUALITY_DIR = f"{SAMPLE_DIR}/4_quality_ont_assembly"
PLASMID_DIR = f"{SAMPLE_DIR}/plasmids"

# Files requested by rule all.
TARGETS = []

BANNER = r"""
      _   _                       _                   _
     | \ | |                     | |                 | |
     |  \| |  __ _  _ __    ___  | |__    __ _   ___ | |_  __ _
     | .   | / _  || '_ \  / _ \ | '_ \  / _  | / __|| __|/ _  |
     | |\  || (_| || | | || (_) || |_) || (_| || (__ | |_| (_| |
     |_| \_| \__,_||_| |_| \___/ |_.__/  \__,_| \___| \__|\__,_|

     Assemble Oxford Nanopore sequencing data of bacterial genomes
"""


def one_of(names):
    """Return a pattern that matches only these names, and nothing if there are none."""
    return "|".join(re.escape(name) for name in names) or "(?!)"


wildcard_constraints:
    sample=one_of(SAMPLES),


def read_table(path):
    with open(path) as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def samples_with_problems(table):
    """Return a text that lists the samples with an issue or a warning, or an empty text if there are none."""
    if not Path(table).exists():
        return ""
    lines = [
        f"  {row['status']} {row['sample']}: {row['warnings']}\n"
        for row in read_table(table)
        if row.get("status") in ("ISSUE", "WARNING")
    ]
    return "".join(
        [
            "Samples that need attention:\n",
            *lines,
            "See 'Data interpretation' in the README.\n",
        ]
        if lines
        else []
    )


def raw_long_reads(wildcards):
    return SAMPLES[wildcards.sample]["nanopore"]


def raw_short_reads(wildcards):
    row = SAMPLES[wildcards.sample]
    return [row["illumina_read1"], row["illumina_read2"]]
