"""Describe an assembly in one row: whether it needs attention, why, and its most important values.

OK: no problem was found. WARNING: the chromosome is not closed, or Medaka made large or clustered changes.
ISSUE: sequence is missing or wrong.
Only the contigs of the final assembly count.
"""
import argparse
import csv
import sys


FIELDS = (
    "sample", "status", "warnings", "genome_size_bp", "assembly_bp", "contigs", "chromosome_pct", "chromosome_circular",
    "circular_contigs", "mean_coverage_x", "read_n50_bp", "flye_run", "gaps", "contigs_removed", "medaka_changes",
    "medaka_warning", "nanopore",
)


def read_table(path):
    with open(path) as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def describe_gap(gap):
    """Describe a place where the reads do not agree with the assembly of Flye."""
    contig, reads = gap["contig"], f"{gap['reads']} of {gap['all_reads']} reads"
    if gap["at_closing_point"] == "yes":
        size = "sequence is" if gap["size_bp"] == "NA" else f"about {gap['size_bp']} bp are"
        if gap["type"] == "extra":
            return f"about {gap['size_bp']} bp too much at the end or the start of {contig} ({reads})"
        return f"{size} missing between the end and the start of {contig} ({reads})"
    place = f"{contig} at position {gap['position']} of flye_assembly.fasta ({reads})"
    if gap["type"] == "join":
        return f"wrong join in {place}"
    return f"about {gap['size_bp']} bp {'are missing' if gap['type'] == 'missing' else 'too much'} in {place}"


def describe_changes(medaka, contigs):
    """Return the issues, the warnings and the table columns for the changes of Medaka in these contigs."""
    regions = [region for region in read_table(medaka) if region["contig"] in contigs]
    issues = [f"Medaka inserted {region['left_out_bp']} bp into {region['contig']} at position {region['start']}. "
              "The insertion was left out, and sequence is probably missing there"
              for region in regions if int(region["left_out_bp"])]
    others = sum(region["warning"] == "yes" and not int(region["left_out_bp"]) for region in regions)
    warnings = [f"large or clustered Medaka changes in {others} region(s), see medaka_changes.tsv"] if others else []
    return issues, warnings, {
        "medaka_changes": sum(int(region[kind]) for region in regions
                              for kind in ("substitutions", "insertions", "deletions")),
        "medaka_warning": "yes" if issues or warnings else "no",
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sample", required=True)
    parser.add_argument("--nanopore", required=True, help="Raw Nanopore reads, for the sample sheet of autocycler-smk")
    parser.add_argument("--contigs", required=True, help="Contigs of the final assembly (coverage_per_contig.tsv)")
    parser.add_argument("--coverage", required=True, help="Sample and mean coverage, without a header")
    parser.add_argument("--runs", required=True, help="flye_runs.tsv")
    parser.add_argument("--gaps", required=True, help="assembly_gaps.tsv")
    parser.add_argument("--medaka", help="medaka_changes.tsv, only with long-read polishing")
    parser.add_argument("--genome-size", help="File with the genome size, if it is known")
    parser.add_argument("--read-stats", help="Statistics of the raw reads, if they were calculated")
    args = parser.parse_args()

    lengths, circular = {}, set()
    for contig in read_table(args.contigs):
        lengths[contig["contig_nr"]] = int(contig["length"])
        if contig["circ."] == "Y":
            circular.add(contig["contig_nr"])
    chromosome = max(lengths, key=lengths.get, default=None)
    gaps = [gap for gap in read_table(args.gaps) if gap["contig"] in lengths]
    flye = next(run for run in read_table(args.runs) if run["used"] == "yes")
    with open(args.coverage) as handle:
        coverage = handle.read().split("\t")[-1].strip()
    row = {
        "sample": args.sample,
        "assembly_bp": sum(lengths.values()),
        "contigs": len(lengths),
        "chromosome_circular": "yes" if chromosome in circular else "no",
        "circular_contigs": f"{len(circular)} of {len(lengths)}",
        "mean_coverage_x": coverage,
        "flye_run": flye["flye_run"],
        "gaps": len(gaps),
        "contigs_removed": int(flye["contigs"]) - len(lengths),
        "nanopore": args.nanopore,
    }
    if args.genome_size:
        with open(args.genome_size) as handle:
            row["genome_size_bp"] = int(handle.read())
        row["chromosome_pct"] = round(100 * lengths.get(chromosome, 0) / row["genome_size_bp"], 1)
    if args.read_stats:
        row["read_n50_bp"] = read_table(args.read_stats)[0]["n50"]

    issues = [describe_gap(gap) for gap in gaps]
    warnings = []
    # A gap between the end and the start of the chromosome is already an issue.
    open_ends = {gap["contig"] for gap in gaps if gap["at_closing_point"] == "yes"}
    if chromosome and chromosome not in circular | open_ends:
        warnings.append(f"Chromosome not closed: the reads do not connect the end and the start of {chromosome}, "
                        f"the longest contig ({lengths[chromosome]} bp)")
    if args.medaka:
        medaka_issues, medaka_warnings, columns = describe_changes(args.medaka, lengths)
        issues += medaka_issues
        warnings += medaka_warnings
        row.update(columns)
    if issues:
        issues[0] = f"Potential structural error: {issues[0]}"
    row["status"] = "ISSUE" if issues else "WARNING" if warnings else "OK"
    row["warnings"] = "; ".join(issues + warnings) or "none"

    writer = csv.DictWriter(sys.stdout, FIELDS, restval="NA", delimiter="\t", lineterminator="\n")
    writer.writeheader()
    writer.writerow(row)


if __name__ == "__main__":
    main()
