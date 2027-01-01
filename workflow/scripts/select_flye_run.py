"""Select the better one of two Flye runs. Without a second run, the first one is used."""
import argparse
import csv
import shutil
from pathlib import Path

# The second run must reach this share of the length of the longest contig, because it can be more fragmented.
MIN_LENGTH_SHARE = 0.9
# The files of Flye that are kept, with their new names.
FILES = {
    "assembly.fasta": "flye_assembly.fasta",
    "assembly_info.txt": "assembly_info.txt",
    "assembly_graph.gfa": "assembly_graph.gfa",
    "flye.log": "flye.log",
}


def read_table(path):
    with open(path) as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def describe(number, gaps, circles):
    contigs = read_table(circles)
    lengths = [int(contig["length"]) for contig in contigs]
    return {
        "flye_run": number,
        "contigs": len(contigs),
        # A circle with a gap counts as well, because the gaps are counted separately.
        "circular_contigs": sum("Y" in (contig["circular_in_flye"], contig["closed"]) for contig in contigs),
        "assembly_bp": sum(lengths),
        "longest_contig_bp": max(lengths, default=0),
        "gaps": len(read_table(gaps)),
    }


def is_better(second, first):
    return (second["gaps"] < first["gaps"]
            and second["circular_contigs"] >= first["circular_contigs"]
            and second["longest_contig_bp"] >= MIN_LENGTH_SHARE * first["longest_contig_bp"])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--runs", nargs="+", required=True, help="Output folders of Flye, the first run first")
    parser.add_argument("--gaps", nargs="+", required=True, help="Gaps of each run (find_assembly_gaps.py)")
    parser.add_argument("--circles", nargs="+", required=True, help="Closed contigs of each run (same script)")
    parser.add_argument("--outdir", required=True, help="Folder for the files of the selected run")
    args = parser.parse_args()

    runs = [describe(number, *paths) for number, paths in enumerate(zip(args.gaps, args.circles), start=1)]
    selected = 1 if len(runs) > 1 and is_better(runs[1], runs[0]) else 0
    outdir = Path(args.outdir)
    for source, target in FILES.items():
        shutil.copyfile(Path(args.runs[selected]) / source, outdir / target)
    shutil.copyfile(args.gaps[selected], outdir / "assembly_gaps.tsv")
    shutil.copyfile(args.circles[selected], outdir / "circular_contigs.tsv")
    with open(outdir / "flye_runs.tsv", "w", newline="") as handle:
        writer = csv.DictWriter(handle, [*runs[0], "used"], delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for number, run in enumerate(runs):
            writer.writerow({**run, "used": "yes" if number == selected else "no"})


if __name__ == "__main__":
    main()
