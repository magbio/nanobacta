"""Read and check the samples of a run.

The nanobacta command runs this file. It checks the sample sheet and the start of each FASTQ file, and
prints a clean sample sheet. The workflow reads its sample sheet with load_samples().
"""

import argparse
import csv
import io
import os
import re
import subprocess
import sys
import zlib
from concurrent.futures import ThreadPoolExecutor

COLUMNS = ["sample", "data_type", "nanopore", "illumina_read1", "illumina_read2", "genome_size"]
# Columns that must contain a file, for each data type.
READ_COLUMNS = {
    "nanopore": ["nanopore"],
    "hybrid": ["nanopore", "illumina_read1", "illumina_read2"],
}

REQUIREMENTS = """What is needed:
  sample           Name of the sample, different for each row
  data_type        nanopore or hybrid, the same for all rows
  nanopore         Path of the Nanopore reads (FASTQ, compressed with gzip or not)
  illumina_read1   Path of the forward Illumina reads, only for hybrid
  illumina_read2   Path of the reverse Illumina reads, only for hybrid
  genome_size      Optional. Number of bases, for example 5000000 or 5m. Estimated if empty
The order of the columns does not matter. Other columns are ignored.

Example for nanopore:
  sample,data_type,nanopore
  sample_01,nanopore,/path/to/sample_01.fastq.gz

Example for hybrid:
  sample,data_type,nanopore,illumina_read1,illumina_read2
  sample_02,hybrid,/path/to/sample_02.fastq.gz,/path/to/sample_02_R1.fastq.gz,/path/to/sample_02_R2.fastq.gz"""

BLOCK = 65536  # Bytes that are read from the start of each FASTQ file.
OTHER_COMPRESSION = {b"BZh": "bzip2", b"PK\x03\x04": "zip", b"\xfd7zXZ": "xz", b"\x28\xb5\x2f\xfd": "zstd"}
ILLUMINA_NAME = re.compile(r"@[^ :]+:\d+:[^ :]+:\d+:\d+:\d+:\d+ [12]:[YN]:")
MAX_ILLUMINA_LENGTH = 1000
MIN_GENOME_SIZE = 10000


class SampleError(Exception):
    """The samples cannot be used. The message explains why."""


# ------------------------------------------------------------
# Sample sheet
# ------------------------------------------------------------
def excel_to_csv(path):
    """Return the sheet named Sample_sheet, as in the template, or the first sheet."""

    def csvtk(*options):
        command = ["csvtk", "xlsx2csv", *options, path]
        return subprocess.run(command, check=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE).stdout

    try:
        names = csvtk("--list-sheets").decode().split("\n")
        named = any(line.split("\t")[-1] == "Sample_sheet" for line in names)
        return csvtk("-n", "Sample_sheet") if named else csvtk()
    except FileNotFoundError:
        raise SampleError(f"csvtk is needed to read Excel files. Install it, or save {path} as CSV")
    except subprocess.CalledProcessError as error:
        raise SampleError(f"The Excel file {path} cannot be read: {error.stderr.decode().strip()}")


def read_table(path):
    """Return the rows of an Excel, CSV or TSV file as (line number, cells). The format is detected."""
    try:
        with open(path, "rb") as handle:
            data = handle.read()
    except OSError as error:
        raise SampleError(f"The sample sheet {path} cannot be read: {error.strerror}")
    if data.startswith(b"PK\x03\x04"):
        data = excel_to_csv(path)
    elif data.startswith(b"\xd0\xcf\x11\xe0"):
        raise SampleError(f"{path} is an old Excel file (.xls). Save it as .xlsx or CSV")
    elif data.startswith(b"\x1f\x8b"):
        raise SampleError(f"{path} is a compressed file and not a sample sheet")

    if data.startswith((b"\xff\xfe", b"\xfe\xff")):
        text = data.decode("utf-16", errors="replace")
    else:
        try:
            text = data.decode("utf-8-sig")
        except UnicodeDecodeError:
            text = data.decode("cp1252", errors="replace")
    # Excel writes semicolons instead of commas in some languages.
    header = text.lstrip().split("\n", 1)[0]
    delimiter = max(",;\t", key=header.count)
    reader = csv.reader(io.StringIO(text, newline=""), delimiter=delimiter, skipinitialspace=True)
    rows = ((reader.line_num, [cell.strip() for cell in row]) for row in reader)
    return [(line, row) for line, row in rows if any(row) and not row[0].startswith("#")]


def name_problem(name):
    if not name:
        return "the sample name is missing"
    if not re.fullmatch(r"[a-zA-Z0-9]+([-._][a-zA-Z0-9]+)*", name):
        return "the sample name is invalid. Use letters and digits, with single '-', '_' or '.' between them"
    if name.isdigit():
        return "the sample name must not consist of digits only"
    return None


def parse_genome_size(text):
    """Return sizes such as 5000000, 5m or 4.8Mb as a number of bases, and the problem or None."""
    match = re.fullmatch(r"(\d+(?:\.\d+)?(?:e\+?\d+)?)\s*([kmg]?)(?:b|bp)?", text.lower())
    if not match:
        return text, (
            f"genome_size is '{text}', but must be a number, for example 5000000 or 5m. "
            "Leave the cell empty to estimate the size"
        )
    size = round(float(match[1]) * {"": 1, "k": 1e3, "m": 1e6, "g": 1e9}[match[2]])
    if size < MIN_GENOME_SIZE:
        return size, f"genome_size is only {size} bases. For 5 million bases, write 5m or 5000000"
    return size, None


def label(sample):
    """Return the text that introduces a problem of this sample."""
    name = f"ample '{sample['sample']}'"
    return f"Line {sample['line']}, s{name}" if sample.get("line") else f"S{name}"


def parse_sheet(path):
    """Return the samples, the names of the columns, and the problems of a sample sheet."""
    table = read_table(path)
    header = [re.sub(r"[ -]+", "_", cell.lower()) for cell in table[0][1]] if table else []
    columns = [name for name in header if name]
    missing = [name for name in COLUMNS[:3] if name not in columns]
    problems = [f"The column '{name}' is missing" for name in missing]
    if len(columns) == 1:
        problems.insert(0, "Only one column was found. Separate the columns with commas, semicolons or tabs")
    if problems:
        return [], columns, problems

    samples, lines = [], {}
    for line, cells in table[1:]:
        row = dict(zip(reversed(header), reversed(cells + [""] * (len(header) - len(cells)))))
        sample = {name: row.get(name, "") for name in COLUMNS}
        if not any(sample.values()):
            continue
        name = sample["sample"] = re.sub(r"\s+", "_", sample["sample"])
        data_type = sample["data_type"] = sample["data_type"].lower()
        sample["line"] = line
        samples.append(sample)

        problem = name_problem(name)
        if problem:
            problems.append(f"{label(sample)}: {problem}")
        elif name in lines:
            problems.append(f"{label(sample)}: the name is already used in line {lines[name]}")
        lines.setdefault(name, line)
        if data_type not in READ_COLUMNS:
            problem = f"data_type is '{data_type}'" if data_type else "data_type is empty"
            problems.append(f"{label(sample)}: {problem}. Write nanopore or hybrid")
        for column in READ_COLUMNS.get(data_type, []):
            if column in columns and not sample[column]:
                problems.append(f"{label(sample)}: {column} is empty, but a {data_type} sample needs it")

        if sample["genome_size"]:
            sample["genome_size"], problem = parse_genome_size(sample["genome_size"])
            if problem:
                problems.append(f"{label(sample)}: {problem}")

    data_types = {sample["data_type"] for sample in samples} & set(READ_COLUMNS)
    if not samples:
        problems.append("The sheet contains no samples")
    if len(data_types) > 1:
        problems.append("The sheet contains nanopore and hybrid samples. Use a separate sheet and run for each type")
    if "hybrid" in data_types:
        for column in READ_COLUMNS["hybrid"]:
            if column not in columns:
                problems.append(f"The column '{column}' is missing, but hybrid samples need it")
    return samples, columns, problems


def list_problems(problems, shown=20):
    lines = ["Problems:", *(f"  - {problem}" for problem in problems[:shown])]
    if len(problems) > shown:
        lines.append(f"  ... and {len(problems) - shown} more")
    return "\n".join(lines)


def sheet_error(path, columns, problems):
    found = " ".join(f"[{name}]" for name in columns) or "none"
    return SampleError(
        f"The sample sheet cannot be used: {path}\n\n{list_problems(problems)}\n\n"
        f"Columns found: {found}\n\n{REQUIREMENTS}"
    )


def load_samples(path):
    """Return the samples of a sheet by name, without a check of the FASTQ files."""
    samples, columns, problems = parse_sheet(path)
    if problems:
        raise sheet_error(path, columns, problems)
    return {sample["sample"]: sample for sample in samples}


# ------------------------------------------------------------
# FASTQ files
# ------------------------------------------------------------
def full_path(path, folders):
    """Return the absolute path of a file. A relative path is searched in the folders."""
    path = os.path.expanduser(path)
    candidates = [os.path.abspath(os.path.join(folder, path)) for folder in folders]
    return next((candidate for candidate in candidates if os.path.exists(candidate)), candidates[0])


def decompress_start(data):
    """Return the text at the start of gzip data, which can consist of several parts."""
    text = b""
    while data and len(text) < BLOCK:
        part = zlib.decompressobj(31)
        text += part.decompress(data, BLOCK - len(text))
        data = part.unused_data
    return text


def check_reads(path):
    """Return the problem of a FASTQ file, or None, and the name and length of its first read."""
    nothing = ("", 0)
    if re.search(r"[\s,]", path):
        return f"the path must not contain spaces or commas: {path}", nothing
    try:
        with open(path, "rb") as handle:
            data = handle.read(BLOCK)
    except FileNotFoundError:
        return f"the file does not exist: {path}", nothing
    except OSError as error:
        return f"the file cannot be read ({error.strerror}): {path}", nothing

    for start, name in OTHER_COMPRESSION.items():
        if data.startswith(start):
            return f"the file is compressed with {name}. Use gzip or no compression: {path}", nothing
    # Flye and fastp decide by the name if a file is compressed.
    compressed = data.startswith(b"\x1f\x8b")
    if compressed and not path.endswith(".gz"):
        return f"the file is compressed, but its name does not end with .gz. Rename it: {path}", nothing
    if data and not compressed and path.endswith(".gz"):
        return f"the file is not compressed, but its name ends with .gz. Rename it: {path}", nothing

    try:
        text = decompress_start(data) if compressed else data
    except zlib.error:
        return f"the file is damaged: {path}", nothing
    if not text:
        return f"the file contains no reads: {path}", nothing
    lines = [line.rstrip(b"\r") for line in text.split(b"\n")]
    if lines[0].startswith(b">"):
        return f"the file is in FASTA format, but FASTQ is needed: {path}", nothing
    if not lines[0].startswith(b"@") or (len(lines) > 3 and not lines[2].startswith(b"+")):
        return f"the file is not in FASTQ format: {path}", nothing
    # The last line can be cut off, because only the start of the file was read.
    if len(lines) > 4 and len(lines[1]) != len(lines[3]):
        return f"the file is damaged. Bases and qualities of its first read differ in length: {path}", nothing
    if len(lines) < 4 and max(len(data), len(text)) < BLOCK:
        return f"the file is incomplete: {path}", nothing
    return None, (lines[0].decode("ascii", "replace"), len(lines[1]))


def pair_name(name):
    """Return the name of a read without the part that differs between R1 and R2."""
    return re.sub(r"[/._][12]$", "", (name.split() or [""])[0])


def check_files(samples):
    """Return the problems and warnings of all FASTQ files. The files are read in parallel."""
    files = [(sample, column) for sample in samples for column in READ_COLUMNS[sample["data_type"]]]
    with ThreadPoolExecutor(max_workers=16) as pool:
        results = list(pool.map(check_reads, [sample[column] for sample, column in files]))

    problems, warnings, first_reads, users = [], [], {}, {}
    for (sample, column), (problem, (name, length)) in zip(files, results):
        path = sample[column]
        if not problem and column == "nanopore" and ILLUMINA_NAME.match(name):
            problem = f"the file contains Illumina reads: {path}"
        if not problem and column != "nanopore" and length > MAX_ILLUMINA_LENGTH:
            problem = f"the file contains long reads and no Illumina reads: {path}"
        if problem:
            problems.append(f"{label(sample)}, {column}: {problem}")
            continue
        first_reads[sample["sample"], column] = name
        users.setdefault(path, []).append(sample["sample"])

    for path, names in users.items():
        if len(set(names)) > 1:
            warnings.append(f"The same file is used for the samples {', '.join(names)}: {path}")
    for sample in samples:
        if sample["data_type"] != "hybrid":
            continue
        if sample["illumina_read1"] == sample["illumina_read2"]:
            problems.append(f"{label(sample)}: illumina_read1 and illumina_read2 are the same file")
            continue
        names = [first_reads.get((sample["sample"], column)) for column in ("illumina_read1", "illumina_read2")]
        if all(names) and pair_name(names[0]) != pair_name(names[1]):
            warnings.append(
                f"{label(sample)}: the Illumina files start with different reads "
                f"({' and '.join(name.split()[0] for name in names)}). Check that they belong together"
            )
    return problems, warnings


# ------------------------------------------------------------
# Command line
# ------------------------------------------------------------
def main():
    parser = argparse.ArgumentParser(description="Check the samples and print a clean sample sheet.")
    parser.add_argument("--sheet", help="sample sheet (Excel, CSV or TSV)")
    parser.add_argument("--sample", help="name of a single sample")
    for column in READ_COLUMNS["hybrid"]:
        parser.add_argument(f"--{column}", default="", help="reads of the single sample")
    parser.add_argument("--skip-file-checks", action="store_true", help="do not open the FASTQ files")
    arguments = parser.parse_args()

    columns, folders = COLUMNS, [os.getcwd()]
    if arguments.sheet:
        samples, columns, problems = parse_sheet(arguments.sheet)
        folders.append(os.path.dirname(os.path.abspath(arguments.sheet)))
    else:
        sample = {column: getattr(arguments, column) for column in READ_COLUMNS["hybrid"]}
        sample["sample"] = re.sub(r"\s+", "_", arguments.sample)
        sample["data_type"] = "hybrid" if sample["illumina_read1"] else "nanopore"
        samples = [sample]
        problem = name_problem(sample["sample"])
        problems = [f"{label(sample)}: {problem}"] if problem else []

    for sample in samples:
        for column in READ_COLUMNS["hybrid"]:
            if column not in READ_COLUMNS.get(sample["data_type"], []):
                sample[column] = ""
            elif sample[column]:
                sample[column] = full_path(sample[column], folders)
    warnings = []
    if not arguments.skip_file_checks:
        # Samples with an empty cell or a wrong data type are already part of the problems.
        complete = [
            sample
            for sample in samples
            if sample["data_type"] in READ_COLUMNS
            and all(sample[column] for column in READ_COLUMNS[sample["data_type"]])
        ]
        file_problems, warnings = check_files(complete)
        problems += file_problems

    for warning in warnings:
        print(f"[WARNING]: {warning}", file=sys.stderr)
    if problems and arguments.sheet:
        raise sheet_error(arguments.sheet, columns, problems)
    if problems:
        raise SampleError(f"The reads cannot be used.\n\n{list_problems(problems)}")
    writer = csv.DictWriter(sys.stdout, COLUMNS, extrasaction="ignore", lineterminator="\n")
    writer.writeheader()
    writer.writerows(samples)


if __name__ == "__main__":
    try:
        main()
    except SampleError as error:
        sys.exit(f"\nError: {error}\n")
