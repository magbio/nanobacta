"""Shared by the tests: paths, test files and calls of Snakemake and the nanobacta command."""

import gzip
import os
import re
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
HEADER = "sample,data_type,nanopore,illumina_read1,illumina_read2\n"
CONDA_PREFIX = os.environ.get("NANOBACTA_CONDA_PREFIX", str(ROOT / "condaenvs"))


def write_fastq(path, text="@read\nACGT\n+\nFFFF\n"):
    with (gzip.open if path.suffix == ".gz" else open)(path, "wt") as handle:
        handle.write(text)
    return path


def call(command, folder):
    settings = {"XDG_CONFIG_HOME": str(Path(folder) / "xdg"), "NANOBACTA_DEFAULTS": str(Path(folder) / "home/defaults.yaml")}
    environment = {**os.environ, **settings}
    return subprocess.run(
        [str(part) for part in command],
        cwd=folder,
        env=environment,
        text=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
    )


def nanobacta(folder, *arguments):
    """Configure a run without starting it."""
    return call([ROOT / "bin" / "nanobacta", *arguments, "-X"], folder)


def snakemake(folder, *arguments):
    """Run the workflow in a folder that contains config/config.yaml."""
    return call(["snakemake", "-s", ROOT / "workflow" / "Snakefile", "-c", "2", *arguments], folder)


def planned_jobs(output):
    """Return the number of jobs of each rule from a Snakemake dry run."""
    return {rule: int(count) for rule, count in re.findall(r"^(\w+) +(\d+)$", output, re.MULTILINE)}
