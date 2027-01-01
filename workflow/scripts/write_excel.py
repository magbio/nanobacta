"""Write several TSV files to one Excel file, with one sheet per table.

A column becomes numeric only if all its values are numbers. Names always stay text, because Excel would otherwise
change the sample 001 to 1, and 12E3 to 12000.
"""
import argparse
import csv
import re
import sys
from pathlib import Path

from openpyxl import Workbook
from openpyxl.cell.cell import ILLEGAL_CHARACTERS_RE
from openpyxl.styles import Font
from openpyxl.utils import get_column_letter

NAMES = {"sample", "sample_name", "contig", "contig_nr"}  # Columns that always stay text
MISSING = {"", "NA"}
NUMBER = re.compile(r"-?(0|[1-9][0-9]*)(\.[0-9]+)?([eE][+-]?[0-9]+)?")
MAX_DIGITS = 15  # Excel replaces the following digits with zeros
MAX_ROWS = 1_048_576  # Rows of an Excel sheet
MAX_WIDTH = 60  # Widest column, in characters


def read_table(path):
    """Return the rows of a TSV file, all with the same number of columns. The first one is the header."""
    with open(path, newline="", encoding="utf-8-sig", errors="replace") as handle:
        rows = [row for row in csv.reader(handle, delimiter="\t") if row]
    columns = max(map(len, rows), default=0)
    return [[ILLEGAL_CHARACTERS_RE.sub("", value) for value in row] + [""] * (columns - len(row)) for row in rows]


def is_number(value):
    return bool(NUMBER.fullmatch(value)) and sum(character.isdigit() for character in value) <= MAX_DIGITS


def convert(name, values):
    """Return the values of a column as numbers if all of them are numbers, and otherwise as text."""
    if name.lower() in NAMES or not all(is_number(value) for value in values if value not in MISSING):
        return values
    return [value if value in MISSING else float(value) if re.search("[.eE]", value) else int(value)
            for value in values]


def sheet_name(path, used):
    """Return the file name as a sheet name that Excel accepts: at most 31 characters, and each name once."""
    name = base = re.sub(r"[\[\]:*?/\\']", "_", Path(path).stem)[:31]
    number = 1
    while name.lower() in used:
        number += 1
        name = f"{base[:30 - len(str(number))]}_{number}"
    used.add(name.lower())
    return name


def add_sheet(workbook, name, rows):
    sheet = workbook.create_sheet(name)
    for column, (header, *values) in enumerate(zip(*rows), start=1):
        for row, value in enumerate([header, *convert(header, values)], start=1):
            if value == "":
                continue
            cell = sheet.cell(row, column, value)
            if isinstance(value, str):
                cell.data_type = "s"  # Text that starts with = is not a formula
        sheet.cell(1, column).font = Font(bold=True)
        width = max(map(len, [header, *values]))
        sheet.column_dimensions[get_column_letter(column)].width = min(width, MAX_WIDTH) + 2
    sheet.freeze_panes = "B2"  # The header and the sample names stay visible


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("tables", nargs="+", help="TSV files with a header. Empty files are left out")
    parser.add_argument("-o", "--output", required=True, help="Excel file (.xlsx)")
    args = parser.parse_args()
    workbook = Workbook()
    workbook.remove(workbook.active)
    used = set()
    for path in args.tables:
        rows = read_table(path)
        if len(rows) > MAX_ROWS:
            print(f"{path} is left out, because it has more rows than an Excel sheet", file=sys.stderr)
        elif rows:
            add_sheet(workbook, sheet_name(path, used), rows)
    if not workbook.sheetnames:
        sys.exit("No Excel file was written, because all tables are empty")
    workbook.save(args.output)


if __name__ == "__main__":
    main()
