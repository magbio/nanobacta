"""Describe an assembly in one row: whether it needs attention, why, and its most important values.

OK: no problem was found. WARNING: the chromosome is not closed, a plasmid is contained several times, a contig is only
a copy of a part of the chromosome, or Medaka made large or clustered changes.
ISSUE: sequence is missing or wrong, or no contig is left.
Only the contigs of the final assembly count.
"""
import argparse
import csv
import sys
from collections import defaultdict

# Limits for plasmids that are contained several times. In assemblies of known genomes, at most a third of a
# correct plasmid was found a second time in the same plasmid, and at most 72% in another plasmid.
MIN_SIMILARITY = 0.8  # Matching bases of an alignment
MIN_REPEATED = 0.5  # Share of a contig that is found again in the same contig
MIN_CONTAINED = 0.9  # Share of a contig that is found in another contig
MIN_IDENTITY = 0.99  # Matching bases of an alignment, for copies of a part of the chromosome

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


def covered(intervals):
    """Return the number of bases in the intervals. Overlaps count once."""
    bases = end = 0
    for start, stop in sorted(intervals):
        bases += max(0, stop - max(start, end))
        end = max(end, stop)
    return bases


def describe_copies(paf, lengths, chromosome):
    """Describe contigs that contain the same sequence several times, or that are part of another contig."""
    within, between = defaultdict(list), defaultdict(list)
    with open(paf) as handle:
        for line in handle:
            query, _, start, stop, strand, target, _, start_2, stop_2, matches, size = line.split("\t")[:11]
            if int(matches) < MIN_SIMILARITY * int(size):
                continue
            here, there = (int(start), int(stop)), (int(start_2), int(stop_2))
            if query != target:
                between[query, target].append(here)
                between[target, query].append(there)
            elif strand == "+":
                within[query] += [here, there]
                # The distance between the two places of the longest match is the size of one copy.
                within[query, "size"].append((here[1] - here[0], abs(there[0] - here[0])))
    messages = []
    for contig, length in lengths.items():
        if covered(within[contig]) >= MIN_REPEATED * length:
            copy = max(within[contig, "size"])[1]
            messages.append(f"{contig} ({length} bp) contains the same {copy} bp about {length / copy:.1f} times")
    reported = set()
    for (contig, other), places in between.items():
        # A plasmid can also be a real part of the chromosome.
        if chromosome in (contig, other) or (other, contig) in reported:
            continue
        if covered(places) >= MIN_CONTAINED * lengths[contig]:
            reported.add((contig, other))
            messages.append(f"{contig} ({lengths[contig]} bp) is also contained in {other}")
    return messages


def describe_extra_contigs(paf, lengths, chromosome, circular, depths):
    """Describe contigs that are only a copy of a part of the chromosome. A circular contig can be a real plasmid."""
    places = defaultdict(list)
    with open(paf) as handle:
        for line in handle:
            query, _, start, stop, _, target, _, start_2, stop_2, matches, size = line.split("\t")[:11]
            if int(matches) < MIN_IDENTITY * int(size):
                continue
            if target == chromosome:
                places[query].append((int(start), int(stop)))
            if query == chromosome:
                places[target].append((int(start_2), int(stop_2)))
    return [f"{contig} ({length} bp, {depths[contig]:.0f}x) is a copy of a part of the chromosome "
            f"({chromosome}, {depths[chromosome]:.0f}x) and is not circular"
            for contig, length in lengths.items()
            if contig != chromosome and contig not in circular and covered(places[contig]) >= MIN_CONTAINED * length]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sample", required=True)
    parser.add_argument("--nanopore", required=True, help="Raw Nanopore reads, for the sample sheet of autocycler-smk")
    parser.add_argument("--contigs", required=True, help="Contigs of the final assembly (coverage_per_contig.tsv)")
    parser.add_argument("--coverage", required=True, help="Sample and mean coverage, without a header")
    parser.add_argument("--runs", required=True, help="flye_runs.tsv")
    parser.add_argument("--gaps", required=True, help="assembly_gaps.tsv")
    parser.add_argument("--copies", required=True, help="Alignments of the contigs with each other (PAF)")
    parser.add_argument("--plassembler", action="store_true", help="The plasmids were also assembled with Plassembler")
    parser.add_argument("--medaka", help="medaka_changes.tsv, only with long-read polishing")
    parser.add_argument("--genome-size", help="File with the genome size, if it is known")
    parser.add_argument("--read-stats", help="Statistics of the raw reads, if they were calculated")
    args = parser.parse_args()

    lengths, depths, circular = {}, {}, set()
    for contig in read_table(args.contigs):
        lengths[contig["contig_nr"]] = int(contig["length"])
        depths[contig["contig_nr"]] = float(contig["mean_coverage"])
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
    copies = describe_copies(args.copies, lengths, chromosome)
    if copies:
        advice = (f"use plasmids/{args.sample}_plasmids.fasta of Plassembler" if args.plassembler
                  else "assemble the plasmids with --assemble_plasmids true")
        warnings.append(f"Potential plasmid error: {'; '.join(copies)}. To correct it, {advice}, or use autocycler-smk")
    extra = describe_extra_contigs(args.copies, lengths, chromosome, circular, depths)
    if extra:
        warnings.append(f"Potential extra contig: {'; '.join(extra)}. Remove it if its read depth is clearly lower "
                        "than that of the chromosome")
    if args.medaka:
        medaka_issues, medaka_warnings, columns = describe_changes(args.medaka, lengths)
        issues += medaka_issues
        warnings += medaka_warnings
        row.update(columns)
    if issues:
        issues[0] = f"Potential structural error: {issues[0]}"
    if not lengths:
        issues.append("No contig is left after the assembly filter. Check the read depth, --min_cov and --min_len")
    row["status"] = "ISSUE" if issues else "WARNING" if warnings else "OK"
    row["warnings"] = "; ".join(issues + warnings) or "none"

    writer = csv.DictWriter(sys.stdout, FIELDS, restval="NA", delimiter="\t", lineterminator="\n")
    writer.writeheader()
    writer.writerow(row)


if __name__ == "__main__":
    main()
