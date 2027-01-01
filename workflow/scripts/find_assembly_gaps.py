"""Find places where the reads do not agree with the assembly: missing sequence, extra sequence, or a wrong join.

A second table lists which contigs are a closed circle. The contigs must start at the opposite side of the assembly
of Flye, so that their original end and start meet in the middle. Otherwise the reads cannot show whether they belong
together.
"""
import argparse
import csv
import re
import sys
from collections import Counter, namedtuple
from statistics import median

MIN_MAPQ = 20
# A read supports the assembly at a place if it is aligned for at least this length on both sides. A read ends at a
# place if at least this length of the read is not aligned, and the end of the contig is further away.
FLANK = 500
# Differences of several reads with at most this distance are the same place.
MAX_DISTANCE = 200
# A place that is at most this far from the original end and start of the contig lies at this point.
CLOSING_DISTANCE = 500
CIGAR = re.compile(r"(\d+)([MIDNSHP=X])")
FIELDS = ("contig", "position", "type", "size_bp", "reads", "all_reads", "at_closing_point")
CIRCLE_FIELDS = ("contig", "length", "circular_in_flye", "reads_across", "closed")

Alignment = namedtuple("Alignment", "read start end")
Event = namedtuple("Event", "position type size read")


def read_paf(path, min_size):
    """Return {contig: (alignments, events)} for the reads aligned to the contigs."""
    contigs = {}
    with open(path) as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if int(fields[11]) < MIN_MAPQ:
                continue
            read, contig = fields[0], fields[5]
            read_length, read_start, read_end = map(int, fields[1:4])
            length, start, end = map(int, fields[6:9])
            alignments, events = contigs.setdefault(contig, ([], []))
            alignments.append(Alignment(read, start, end))
            before, after = read_start, read_length - read_end
            if fields[4] == "-":
                before, after = after, before
            if before >= FLANK and start >= FLANK:
                events.append(Event(start, "join", before, read))
            if after >= FLANK and end <= length - FLANK:
                events.append(Event(end, "join", after, read))
            cigar = next(tag[5:] for tag in fields[12:] if tag.startswith("cg:Z:"))
            position = start
            for size, operation in CIGAR.findall(cigar):
                size = int(size)
                if operation in "ID" and size >= min_size:
                    events.append(Event(position, "missing" if operation == "I" else "extra", size, read))
                if operation != "I":
                    position += size
    return contigs


def group_events(events):
    groups = []
    for event in sorted(events):
        if groups and event.position - groups[-1][-1].position <= MAX_DISTANCE:
            groups[-1].append(event)
        else:
            groups.append([event])
    return groups


def describe(group):
    """Return the type and the size of a place. The size of a wrong join is unknown."""
    counts = Counter(event.type for event in group if event.type != "join")
    if counts:
        kind, count = counts.most_common(1)[0]
        if count >= len(group) / 10:
            return kind, round(median(event.size for event in group if event.type == kind))
    return "join", "NA"


def reads_across(alignments, position):
    """Return the reads that are aligned on both sides of a position."""
    return {item.read for item in alignments if item.start <= position - FLANK and item.end >= position + FLANK}


def find_gaps(alignments, events, min_reads, min_share):
    """Yield (position, type, size, reads that disagree, all reads) of each place."""
    for group in group_events(events):
        reads = {event.read for event in group}
        if len(reads) < min_reads:
            continue
        position = round(median(event.position for event in group))
        agree = reads_across(alignments, position) - reads
        if len(reads) >= min_share * len(reads | agree):
            yield (position, *describe(group), len(reads), len(reads | agree))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--paf", required=True, help="Reads aligned to the contigs with minimap2 -c --secondary=no")
    parser.add_argument("--info", required=True, help="Contig table of Flye (assembly_info.txt)")
    parser.add_argument("--circles", required=True, help="Output table with the closed contigs")
    parser.add_argument("--min-size", type=int, default=50, help="Shortest difference in bp")
    parser.add_argument("--min-reads", type=int, default=5, help="Lowest number of reads with the difference")
    parser.add_argument("--min-share", type=float, default=0.5, help="Lowest share of the reads with the difference")
    args = parser.parse_args()

    contigs = read_paf(args.paf, args.min_size)
    with open(args.info) as info, open(args.circles, "w", newline="") as circles:
        gap_table = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
        gap_table.writerow(FIELDS)
        circle_table = csv.writer(circles, delimiter="\t", lineterminator="\n")
        circle_table.writerow(CIRCLE_FIELDS)
        for row in csv.DictReader(info, delimiter="\t"):
            contig, length, circular = row["#seq_name"], int(row["length"]), row["circ."]
            alignments, events = contigs.get(contig, ([], []))
            half = length // 2
            middle = length - half
            gap_at_end = False
            for position, *details in find_gaps(alignments, events, args.min_reads, args.min_share):
                at_end = abs(position - middle) <= CLOSING_DISTANCE
                gap_at_end |= at_end
                # The end and the start of a contig that is not circular do not have to belong together.
                if circular == "Y" or not at_end:
                    closing = "yes" if at_end else "no"
                    gap_table.writerow((contig, (position + half) % length, *details, closing))
            # Flye calls some complete circles not circular. If enough reads join the end and the start, it is one.
            across = len(reads_across(alignments, middle))
            closed = not gap_at_end and (circular == "Y" or across >= args.min_reads)
            circle_table.writerow((contig, length, circular, across, "Y" if closed else "N"))


if __name__ == "__main__":
    main()
