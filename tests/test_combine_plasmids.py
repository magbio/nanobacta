"""Tests of scripts/combine_plasmids.py, which combines the final assemblies with the plasmids of Plassembler."""

import csv
import random
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

from helpers import ROOT


class CombinePlasmidsTest(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.folder = Path(temporary.name) / "3_results_all_samples"
        for name in ("0_final_assembly", "plasmids"):
            (self.folder / name).mkdir(parents=True)
        self.random = random.Random(1)

    def bases(self, length):
        return "".join(self.random.choices("ACGT", k=length))

    def write(self, path, contigs):
        (self.folder / path).write_text("".join(f">{name}\n{sequence}\n" for name, sequence in contigs.items()))

    def combine(self, *options):
        return subprocess.run([sys.executable, ROOT / "scripts" / "combine_plasmids.py", self.folder.parent, *options],
                              text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)

    def result(self, sample):
        """Return the names in the combined assembly, and {contig: reason} of the table."""
        folder = self.folder / "combined_assemblies"
        lines = (folder / f"{sample}.fasta").read_text().splitlines()
        with open(folder / "combined_contigs.tsv") as handle:
            rows = [row for row in csv.DictReader(handle, delimiter="\t") if row["sample"] == sample]
        names = [line[1:].split()[0] for line in lines if line.startswith(">")]
        self.assertEqual(sorted(names), sorted(row["contig"] for row in rows if row["used"] == "yes"))
        return names, {row["contig"]: row["reason"] for row in rows}

    def test_small_plasmids_are_replaced(self):
        chromosome, large, doubled, missed, unknown = map(self.bases, (100000, 60000, 2000, 1500, 5000))
        # Plassembler gives the plasmid on the other strand, with another start and with an error.
        other = (large[9000:] + large[:5000] + "A" + large[5000:9000])[::-1].translate(str.maketrans("ACGT", "TGCA"))
        self.write("0_final_assembly/s1.fasta", {
            "contig_1": chromosome, "contig_2": large, "contig_3": doubled * 2, "contig_4": unknown})
        self.write("plasmids/s1_plasmids.fasta", {
            "1 len=60001 circular=True": other, "2 len=2000": doubled[700:] + doubled[:700], "3 len=1500": missed,
            "4 len=3000": chromosome[20000:23000]})
        result = self.combine()
        self.assertEqual(result.returncode, 0, result.stdout)
        names, reasons = self.result("s1")
        self.assertEqual(names, ["contig_1", "contig_2", "contig_4", "plassembler_2", "plassembler_3"])
        self.assertEqual(reasons, {
            "contig_1": "large contig",
            "contig_2": "large contig",
            "contig_3": "replaced by Plassembler",
            "contig_4": "not found by Plassembler",
            "plassembler_1": "contained in a large contig",
            "plassembler_2": "plasmid",
            "plassembler_3": "plasmid",
            "plassembler_4": "contained in a large contig",
        })

    def test_plasmids_with_several_copies(self):
        """Flye can assemble a plasmid as several copies. The size of the contig does not matter."""
        small, large, unknown = map(self.bases, (3000, 30000, 2500))
        contigs = {"contig_1": self.bases(150000), "contig_2": small * 3, "contig_3": (large * 2)[:57000]}
        self.write("0_final_assembly/s1.fasta", {**contigs, "contig_4": unknown * 2})
        self.write("plasmids/s1_plasmids.fasta", {"1": large[9000:] + large[:9000], "2": small})
        self.assertEqual(self.combine().returncode, 0)
        names, reasons = self.result("s1")
        # Plassembler did not find the last plasmid, so its contig is kept.
        self.assertEqual(names, ["contig_1", "plassembler_1", "contig_4", "plassembler_2"])
        self.assertEqual({reasons["contig_2"], reasons["contig_3"]}, {"replaced by Plassembler"})

    def test_sample_without_plasmids(self):
        self.write("0_final_assembly/s1.fasta", {"contig_1": self.bases(60000), "contig_2": self.bases(3000)})
        result = self.combine()
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("no plasmid files were found for: s1", result.stdout)
        self.write("plasmids/s1_plasmids.fasta", {})
        self.assertEqual(self.combine().returncode, 0)
        self.assertEqual(self.result("s1")[0], ["contig_1", "contig_2"])


if __name__ == "__main__":
    unittest.main()
