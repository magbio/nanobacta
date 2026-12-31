"""Tests of the FASTQ checks in workflow/scripts/sample_sheet.py."""

import gzip
import sys
import tempfile
import unittest
from pathlib import Path

from helpers import ROOT, write_fastq

sys.path.insert(0, str(ROOT / "workflow" / "scripts"))
from sample_sheet import check_files, check_reads  # noqa: E402

READ = "@read\nACGT\n+\nFFFF\n"


class ReadsTest(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.folder = Path(temporary.name)

    def problem(self, name, content):
        path = self.folder / name
        path.write_bytes(content if isinstance(content, bytes) else content.encode())
        return check_reads(str(path))[0]

    def test_correct_files(self):
        long_read = f"@long\n{'ACGT' * 50000}\n+\n{'F' * 200000}\n"
        self.assertIsNone(self.problem("a.fastq", READ))
        self.assertIsNone(self.problem("a.fq.gz", gzip.compress(READ.encode())))
        self.assertIsNone(self.problem("windows.fastq", READ.replace("\n", "\r\n")))
        self.assertIsNone(self.problem("long.fastq", long_read))
        self.assertIsNone(self.problem("long.fastq.gz", gzip.compress(long_read.encode())))
        parts = gzip.compress(b"") + gzip.compress(READ.encode())
        self.assertIsNone(self.problem("parts.fastq.gz", parts))

    def test_wrong_files(self):
        compressed = gzip.compress(READ.encode())
        for message, name, content in (
            ("its name ends with .gz", "a.fastq.gz", READ),
            ("does not end with .gz", "a.fastq", compressed),
            ("compressed with bzip2", "a.fastq.bz2", b"BZh91AY"),
            ("contains no reads", "empty.fastq", ""),
            ("contains no reads", "empty.fastq.gz", gzip.compress(b"")),
            ("in FASTA format", "a.fasta", ">contig\nACGT\n"),
            ("not in FASTQ format", "a.txt", "sample,data_type\n"),
            ("not in FASTQ format", "b.fastq", "@read\nACGT\nFFFF\n@read\n"),
            ("differ in length", "c.fastq", "@read\nACGT\n+\nFF\n"),
            ("incomplete", "d.fastq", "@read\nACG"),
            ("damaged", "e.fastq.gz", compressed[:10] + b"\xff" * 40),
        ):
            with self.subTest(name=name, message=message):
                self.assertIn(message, self.problem(name, content))
        self.assertIn("cannot be read", check_reads(str(self.folder))[0])

    def check(self, nanopore, read1, read2):
        """Return the problems and warnings of a hybrid sample with these first reads."""
        sample = {"sample": "a", "data_type": "hybrid"}
        for column, text in (("nanopore", nanopore), ("illumina_read1", read1), ("illumina_read2", read2)):
            sample[column] = str(write_fastq(self.folder / f"{column}.fastq", text))
        return ["\n".join(messages) for messages in check_files([sample])]

    def test_read_types_and_pairs(self):
        r1, r2 = ("@M01:23:FC:1:1101:15:16 %d:N:0:1\nACGT\n+\nFFFF\n" % number for number in (1, 2))
        self.assertEqual(self.check(READ, r1, r2), ["", ""])
        self.assertEqual(self.check(READ, READ.replace("read", "x/1"), READ.replace("read", "x/2")), ["", ""])
        long_read = f"@long\n{'ACGT' * 500}\n+\n{'F' * 2000}\n"
        problems, _ = self.check(r1, long_read, r2)
        self.assertIn("nanopore: the file contains Illumina reads", problems)
        self.assertIn("illumina_read1: the file contains long reads", problems)
        problems, warnings = self.check(READ, r1, r2.replace(":15:16", ":99:99"))
        self.assertEqual(problems, "")
        self.assertIn("start with different reads", warnings)


if __name__ == "__main__":
    unittest.main()
