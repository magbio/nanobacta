#!/usr/bin/env python3
"""Combine the final assemblies of Nanobacta with the plasmids of Plassembler.

This script is not part of the workflow. Use it after a run with --assemble_plasmids true:

    python scripts/combine_plasmids.py results

Large contigs are taken from the final assembly, because they are usually more accurate there. Small plasmids are
taken from Plassembler, because Flye can miss them or assemble them as several copies:

1. Contigs of the final assembly with at least --min-size bases are kept, unless they consist of several copies of a
   plasmid of Plassembler.
2. A plasmid of Plassembler is added if the kept contigs do not contain it.
3. Each other contig of the final assembly is removed if the added plasmids contain it. Otherwise, it is kept.

"Contain" means that at least 90% of the bases are found in exact matches of 31 bases or more, on any strand.
"""
import argparse
import csv
import sys
from pathlib import Path

K = 31
MIN_SHARE = 0.9
# A contig consists of several copies of a plasmid if the plasmid contains it, although it is this much longer.
MIN_COPIES = 1.5
COMPLEMENT = str.maketrans("ACGTN", "TGCAN")
FIELDS = ("sample", "contig", "length", "source", "used", "reason")


def read_fasta(path):
    """Return {name: (header, sequence)}."""
    contigs = {}
    with open(path) as handle:
        for line in handle:
            if line.startswith(">"):
                name = line[1:].split()[0]
                contigs[name] = (line[1:].strip(), [])
            else:
                contigs[name][1].append(line.strip().upper())
    return {name: (header, "".join(parts)) for name, (header, parts) in contigs.items()}


def words(sequence):
    """Yield all pieces of K bases. The sequence is a circle, so the last pieces continue at its start."""
    circle = sequence + sequence[:K - 1]
    return (circle[i:i + K] for i in range(len(circle) - K + 1))


def both_strands(sequences):
    return {word for sequence in sequences for strand in (sequence, sequence.translate(COMPLEMENT)[::-1])
            for word in words(strand)}


def share(sequence, known):
    """Return the share of the bases that belong to a known piece."""
    bases = end = 0
    for start, word in enumerate(words(sequence)):
        if word in known:
            bases += start + K - max(start, end)
            end = start + K
    return min(1, bases / len(sequence))


def has_copies(sequence, plasmids):
    """Return whether the sequence consists of several copies of one of the plasmids."""
    return any(len(sequence) >= MIN_COPIES * len(plasmid) and share(sequence, both_strands([plasmid])) >= MIN_SHARE
               for _, plasmid in plasmids.values())


def combine(assembly, plasmids, min_size):
    """Return the contigs of the combined assembly as {name: (header, sequence)}, and a row for each contig."""
    contigs, rows = {}, []

    def decide(name, header, sequence, source, used, reason):
        if used:
            contigs[name] = (header, sequence)
        rows.append({"contig": name, "length": len(sequence), "source": source, "used": "yes" if used else "no",
                     "reason": reason})

    chromosome = max(assembly, key=lambda name: len(assembly[name][1]), default=None)
    large = {name: contig for name, contig in assembly.items() if len(contig[1]) >= min_size
             and (name == chromosome or not has_copies(contig[1], plasmids))}
    for name, (header, sequence) in large.items():
        decide(name, header, sequence, "Nanobacta", True, "large contig")
    # Only the pieces of the plasmids are compared, so that the chromosome needs little memory.
    pieces = both_strands(sequence for _, sequence in plasmids.values())
    found = {word for _, sequence in large.values() for word in words(sequence) if word in pieces}
    found |= {word.translate(COMPLEMENT)[::-1] for word in found}
    added = []
    for name, (header, sequence) in plasmids.items():
        contained = share(sequence, found) >= MIN_SHARE
        decide(f"plassembler_{name}", f"plassembler_{header}", sequence, "Plassembler", not contained,
               "contained in a large contig" if contained else "plasmid")
        if not contained:
            added.append(sequence)
    pieces = both_strands(added)
    for name, (header, sequence) in assembly.items():
        if name not in large:
            replaced = share(sequence, pieces) >= MIN_SHARE
            decide(name, header, sequence, "Nanobacta", not replaced,
                   "replaced by Plassembler" if replaced else "not found by Plassembler")
    return contigs, rows


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("results", type=Path, help="Output folder of Nanobacta")
    parser.add_argument("--min-size", type=int, default=50000,
                        help="Contigs from this length are taken from the final assembly (default: 50000)")
    parser.add_argument("--output", type=Path,
                        help="Folder for the new files (default: 3_results_all_samples/combined_assemblies in the results)")
    args = parser.parse_args()

    folder = args.results / "3_results_all_samples"
    output = args.output or folder / "combined_assemblies"
    assemblies = sorted((folder / "0_final_assembly").glob("*.fasta"))
    if not assemblies:
        sys.exit(f"Error: no final assemblies were found in {folder / '0_final_assembly'}")
    plasmids = {path: folder / "plasmids" / f"{path.stem}_plasmids.fasta" for path in assemblies}
    missing = [path.stem for path, file in plasmids.items() if not file.exists()]
    if missing:
        sys.exit(f"Error: no plasmid files were found for: {', '.join(missing)}\n"
                 "Run Nanobacta with -w --assemble_plasmids true first")

    output.mkdir(parents=True, exist_ok=True)
    with open(output / "combined_contigs.tsv", "w", newline="") as handle:
        table = csv.DictWriter(handle, FIELDS, delimiter="\t", lineterminator="\n")
        table.writeheader()
        for path, file in plasmids.items():
            contigs, rows = combine(read_fasta(path), read_fasta(file), args.min_size)
            table.writerows({"sample": path.stem, **row} for row in rows)
            with open(output / path.name, "w") as fasta:
                for header, sequence in sorted(contigs.values(), key=lambda contig: -len(contig[1])):
                    fasta.write(f">{header}\n{sequence}\n")
            added = sum(row["source"] == "Plassembler" and row["used"] == "yes" for row in rows)
            removed = sum(row["source"] == "Nanobacta" and row["used"] == "no" for row in rows)
            print(f"{path.stem}: {len(contigs)} contigs, {added} added from Plassembler, {removed} replaced")
    print(f"The combined assemblies and the table combined_contigs.tsv are in {output}")


if __name__ == "__main__":
    main()
