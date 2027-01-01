"""List the changes that Medaka made to an assembly, mark large or clustered ones, and leave out large insertions."""
import argparse
import csv
import re
import sys
from collections import namedtuple

# Changes with at most this many unchanged bases between them belong to the same region.
MAX_GAP = 100
# Alignments that are shorter are ignored, because they can be matches between repeats.
MIN_ALIGNMENT = 200
CS_OPERATION = re.compile(r"([:*+-])([0-9]+|[a-z]+)")
FIELDS = ("contig", "start", "end", "substitutions", "insertions", "deletions", "largest_indel_bp",
          "replaced_bp", "left_out_bp", "warning")
# A change with its positions in the draft and in the polished contig.
Change = namedtuple("Change", "start end kind size polished_start polished_end")


def read_fasta(path):
    sequences = {}
    with open(path) as handle:
        for line in handle:
            if line.startswith(">"):
                name = line[1:].split()[0]
                sequences[name] = []
            else:
                sequences[name].append(line.strip().upper())
    return {name: "".join(parts) for name, parts in sequences.items()}


def read_alignments(path):
    """Return the alignments between contigs of the same name as {contig: [(start, end, start, end, cs)]}.

    Positions are given in the draft first and in the polished contig second.
    """
    alignments = {}
    with open(path) as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if fields[0] != fields[5] or fields[4] != "+" or int(fields[10]) < MIN_ALIGNMENT:
                continue
            cs = next(tag[5:] for tag in fields[12:] if tag.startswith("cs:Z:"))
            alignments.setdefault(fields[0], []).append(
                (int(fields[7]), int(fields[8]), int(fields[2]), int(fields[3]), cs))
    return alignments


def collinear(alignments):
    """Keep the longest alignments that follow each other in both contigs."""
    kept = []
    for new in sorted(alignments, key=lambda item: item[0] - item[1]):
        if all((new[1] <= old[0] and new[3] <= old[2]) or (new[0] >= old[1] and new[2] >= old[3])
               for old in kept):
            kept.append(new)
    return sorted(kept)


def list_changes(alignments, draft_length, polished_length):
    """Yield the changes of a contig.

    Sequence between two alignments was replaced: the draft and polished versions differ too much
    to be aligned. The difference in length is the size of the insertion or deletion.
    """
    draft_end = polished_end = 0
    for start, end, polished_start, next_polished_end, cs in [
            *alignments, (draft_length, draft_length, polished_length, polished_length, "")]:
        replaced = max(start - draft_end, polished_start - polished_end)
        if replaced:
            difference = (polished_start - polished_end) - (start - draft_end)
            yield Change(draft_end, start, "replaced", replaced, polished_end, polished_start)
            if difference:
                kind = "insertion" if difference > 0 else "deletion"
                yield Change(draft_end, start, kind, abs(difference), polished_end, polished_start)
        position, polished_position = start, polished_start
        for operation, value in CS_OPERATION.findall(cs):
            if operation == ":":
                draft_step = polished_step = int(value)
            elif operation == "*":
                draft_step = polished_step = 1
            else:
                draft_step, polished_step = (0, len(value)) if operation == "+" else (len(value), 0)
            if operation != ":":
                kind = {"*": "substitution", "+": "insertion", "-": "deletion"}[operation]
                yield Change(position, position + draft_step, kind, max(draft_step, polished_step),
                             polished_position, polished_position + polished_step)
            position += draft_step
            polished_position += polished_step
        draft_end, polished_end = end, next_polished_end


def is_large_insertion(change, min_indel):
    return change.kind == "insertion" and 0 < min_indel <= change.size


def leave_out_insertions(draft, polished, changes, min_indel):
    """Return the polished contig with the sequence of the draft in place of each large insertion."""
    parts = []
    position = 0
    for change in changes:
        if is_large_insertion(change, min_indel):
            parts += [polished[position:change.polished_start], draft[change.start:change.end]]
            position = change.polished_end
    return "".join([*parts, polished[position:]])


def group_changes(changes):
    regions = []
    for change in changes:
        if regions and change.start - regions[-1][-1].end <= MAX_GAP:
            regions[-1].append(change)
        else:
            regions.append([change])
    return regions


def summarize(contig, region, min_indel, min_changes):
    counts = {kind: sum(change.kind == kind for change in region)
              for kind in ("substitution", "insertion", "deletion")}
    largest = max((change.size for change in region if change.kind in ("insertion", "deletion")), default=0)
    replaced = max((change.size for change in region if change.kind == "replaced"), default=0)
    left_out = sum(change.size for change in region if is_large_insertion(change, min_indel))
    warning = (min_indel > 0 and max(largest, replaced) >= min_indel
               or min_changes > 0 and sum(counts.values()) >= min_changes)
    start = region[0].start + 1
    end = max(start, *(change.end for change in region))
    return dict(zip(FIELDS, (contig, start, end,
                             counts["substitution"], counts["insertion"], counts["deletion"],
                             largest, replaced, left_out, "yes" if warning else "no")))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--draft", required=True)
    parser.add_argument("--polished", required=True)
    parser.add_argument("--paf", required=True, help="Polished contigs aligned to the draft with minimap2 -c --cs")
    parser.add_argument("--corrected", required=True, help="Output FASTA: polished contigs without large insertions")
    parser.add_argument("--min-indel", type=int, default=50,
                        help="Warn from this length, and leave out insertions from this length. 0 disables both")
    parser.add_argument("--min-changes", type=int, default=10, help="Warn from this number. 0 disables the warning")
    args = parser.parse_args()

    draft, polished = read_fasta(args.draft), read_fasta(args.polished)
    alignments = read_alignments(args.paf)
    writer = csv.DictWriter(sys.stdout, fieldnames=FIELDS, delimiter="\t", lineterminator="\n")
    writer.writeheader()
    corrected = dict(polished)
    for contig, sequence in draft.items():
        if contig not in polished or polished[contig] == sequence:
            continue
        changes = list(list_changes(collinear(alignments.get(contig, [])), len(sequence), len(polished[contig])))
        corrected[contig] = leave_out_insertions(sequence, polished[contig], changes, args.min_indel)
        for region in group_changes(changes):
            writer.writerow(summarize(contig, region, args.min_indel, args.min_changes))
    with open(args.corrected, "w") as handle:
        handle.writelines(f">{contig}\n{sequence}\n" for contig, sequence in corrected.items())


if __name__ == "__main__":
    main()
