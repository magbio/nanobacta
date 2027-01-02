"""Tests of the Snakemake workflow: planned jobs for different settings, and the contig filter."""

import csv
import random
import re
import shutil
import tempfile
import unittest
import zipfile
from pathlib import Path

import yaml
from helpers import CONDA_PREFIX, HEADER, ROOT, call, planned_jobs, snakemake, write_fastq


def read_row(table):
    """Return the first row of a table as {column: value}."""
    with open(table) as handle:
        return next(csv.DictReader(handle, delimiter="\t"))


class WorkflowTest(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.folder = Path(temporary.name)
        for name in ("ont", "r1", "r2"):
            write_fastq(self.folder / f"{name}.fastq.gz")

    def configure(self, data_type, samples=1, **settings):
        short_reads = "r1.fastq.gz,r2.fastq.gz" if data_type == "hybrid" else ","
        rows = [f"s{number},{data_type},ont.fastq.gz,{short_reads}\n" for number in range(samples)]
        (self.folder / "samples.csv").write_text(HEADER + "".join(rows))
        (self.folder / "config").mkdir(exist_ok=True)
        (self.folder / "config" / "config.yaml").write_text(yaml.safe_dump({"samples": "samples.csv", **settings}))

    def plan(self, *arguments, **settings):
        self.configure(*arguments, **settings)
        result = snakemake(self.folder, "-n", "-q", "rules")
        self.assertEqual(result.returncode, 0, result.stdout)
        return planned_jobs(result.stdout)

    def test_polishing_rounds(self):
        for rounds in (1, 2, 3):
            with self.subTest(rounds=rounds):
                jobs = self.plan("hybrid", polypolish_iteration=rounds)
                self.assertEqual(jobs["run_polypolish"], rounds)

    def test_nanopore_samples_use_no_short_read_tools(self):
        jobs = self.plan("nanopore", assemble_plasmids=True)
        self.assertIn("plassembler", jobs)
        for rule in ("trim_short_reads", "run_polypolish", "polish_w_pypolca"):
            self.assertNotIn(rule, jobs)

    def test_modules_can_be_switched_off(self):
        jobs = self.plan(
            "hybrid", READ_QUALITY=False, LONG_READ_POLISH=False, SHORT_READ_POLISH=False,
            ROTATION=False, clean_assemblies=False,
        )
        for rule in (
            "run_nanoq", "run_porechop", "run_filtlong", "run_medaka_polish", "polish_w_pypolca",
            "rotate_genome", "clean_assemblies_from_dcs",
        ):
            self.assertNotIn(rule, jobs)
        for rule in ("filter_assembly_for_coverage", "final_assembly"):
            self.assertIn(rule, jobs)

    def plan_commands(self, *arguments, **settings):
        self.configure(*arguments, **settings)
        result = snakemake(self.folder, "-n", "-p")
        self.assertEqual(result.returncode, 0, result.stdout)
        return result.stdout

    def test_read_preparation(self):
        reads = "results/2_results_per_sample/s0/1_quality_ont_reads"
        commands = self.plan_commands("nanopore", use_rasusa=True)
        for command in (
            "ont.fastq.gz 2> " + f"{reads}/genome_size.log",
            f'--genome-size "$(cat {reads}/genome_size.txt)" -c 100 -s 1 -o {reads}/subsampled.fastq.gz ont.fastq.gz',
            f"--target_bases $((100 * $(cat {reads}/genome_size.txt)))",
            f"-p 95 {reads}/subsampled.fastq.gz",
            f"-i {reads}/filtered.fastq.gz",
            f"--nano-hq {reads}/trimmed.fastq.gz",
        ):
            self.assertIn(command, commands)

    def test_plassembler_gets_subsampled_raw_reads(self):
        reads = "results/2_results_per_sample/s0/1_quality_ont_reads"
        for data_type in ("nanopore", "hybrid"):
            with self.subTest(data_type):
                commands = self.plan_commands(data_type, assemble_plasmids=True)
                self.assertIn(f"-o {reads}/subsampled.fastq.gz ont.fastq.gz", commands)
                self.assertIn(f"--longreads {reads}/subsampled.fastq.gz", commands)
                self.assertIn("-p 95 ont.fastq.gz", commands)

    def test_genome_size_is_estimated_only_if_needed(self):
        self.assertIn("lrge -t", self.plan_commands("nanopore"))
        given = self.plan_commands("nanopore", genome_size=5000000)
        self.assertIn("echo 5000000 >", given)
        self.assertNotIn("lrge", given)
        for settings in ({"use_filtlong": False}, {"filtlong_args": "-t 400000000"}):
            with self.subTest(settings):
                self.assertNotIn("estimate_genome_size", self.plan("nanopore", **settings))
        jobs = self.plan(
            "nanopore", assemble_plasmids=True, use_filtlong=False, rasusa_args="-c 50 -g 5MB"
        )
        self.assertIn("run_rasusa", jobs)
        self.assertNotIn("estimate_genome_size", jobs)

    def test_sample_sheet_without_illumina_columns(self):
        self.configure("nanopore")
        (self.folder / "samples.csv").write_text("sample,data_type,nanopore\ns0,Nanopore,ont.fastq.gz\n")
        self.assertEqual(snakemake(self.folder, "-n", "-q").returncode, 0)
        (self.folder / "samples.csv").write_text("sample,data_type,nanopore\ns0,hybrid,ont.fastq.gz\n")
        result = snakemake(self.folder, "-n")
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("The column 'illumina_read1' is missing, but hybrid samples need it", result.stdout)

    def test_genome_size_of_single_samples(self):
        self.configure("nanopore")
        rows = "s0,nanopore,ont.fastq.gz,5m\ns1,nanopore,ont.fastq.gz,\n"
        (self.folder / "samples.csv").write_text(f"sample,data_type,nanopore,genome_size\n{rows}")
        jobs = planned_jobs(snakemake(self.folder, "-n", "-q", "rules").stdout)
        self.assertEqual((jobs["write_genome_size"], jobs["estimate_genome_size"]), (1, 1))
        self.assertIn("echo 5000000 >", snakemake(self.folder, "-n", "-p").stdout)

    def test_qualimap_runs_for_a_single_sample(self):
        self.assertNotIn("qualimap_multibamqc", self.plan("nanopore", use_qualimap=True))
        jobs = self.plan("nanopore", samples=2, use_qualimap=True)
        self.assertEqual((jobs["qualimap"], jobs["qualimap_multibamqc"]), (2, 1))

    def test_log_files_belong_to_samples(self):
        """The summary steps write no log files, so that the folder with the main results contains only results."""
        commands = self.plan_commands("hybrid", samples=2, assemble_plasmids=True, use_qualimap=True)
        logs = re.findall(r"^ +log: (.+)$", commands, re.MULTILINE)
        self.assertTrue(logs)
        self.assertEqual([log for log in logs if "2_results_per_sample/" not in log], [])

    def test_unknown_setting_is_rejected(self):
        self.configure("nanopore", use_polypolis=True)
        result = snakemake(self.folder, "-n")
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("use_polypolis", result.stdout)

    def test_flye_runs_again_after_a_gap(self):
        """Needs Conda. Installs the environments of the assembly check, rotation and filter if they do not exist."""
        genome = self.bases(40000)
        gap = genome[:-1000]
        error = "Potential structural error: "
        missing = f"{error}about 1000 bp are missing between the end and the start of contig_1"
        not_closed = "Chromosome not closed: the reads do not connect the end and the start of contig_1"
        cases = {
            # sample: (assembly of each run, run that is used, status, start of the warnings)
            "complete": ([genome], "1", "OK", "none"),
            "second_complete": ([gap, genome], "2", "OK", "none"),
            "gap_in_both": ([gap, gap], "1", "ISSUE", missing),
            "second_failed": ([gap, ""], "1", "ISSUE", missing),
            "second_fragmented": ([gap, genome[:20000]], "1", "ISSUE", missing),
            "gap_inside": (
                [genome[:9000] + genome[9500:]] * 2, "1", "ISSUE",
                f"{error}about 500 bp are missing in contig_1 at position 9000",
            ),
            # Flye reports these contigs as not circular. The reads show that the first one is a complete circle.
            "linear_but_complete": ([genome], "1", "OK", "none"),
            "linear": ([genome[:30000]], "1", "WARNING", not_closed),
        }
        self.configure("nanopore", READ_QUALITY=False, LONG_READ_POLISH=False, genome_size=len(genome))
        reads = self.folder / "ont.fastq.gz"
        (self.folder / "samples.csv").write_text(HEADER + "".join(f"{name},nanopore,{reads},,\n" for name in cases))
        write_fastq(reads, "".join(
            f"@read{number}\n{(genome + genome)[number * 1000:number * 1000 + 12000]}\n+\n{'I' * 12000}\n"
            for number in range(40)
        ))
        for name, (assemblies, *_) in cases.items():
            for number, sequence in enumerate(assemblies, start=1):
                folder = self.folder / self.sample_folder(name) / "2_flye_assembly_ont" / f"run_{number}"
                self.write_flye_run(folder, sequence, "N" if name.startswith("linear") else "Y")
        summary = self.folder / "results" / "3_results_all_samples"
        targets = [summary / "samples_for_autocycler.csv"]
        targets += [self.folder / self.sample_folder(name) / "4_quality_ont_assembly/coverage_per_contig.tsv"
                    for name in cases]
        result = snakemake(
            self.folder, *(path.relative_to(self.folder) for path in targets), "--rerun-triggers", "mtime",
            "--use-conda", "--conda-prefix", CONDA_PREFIX,
        )
        self.assertEqual(result.returncode, 0, result.stdout)
        self.assertNotIn("rule run_flye_assembly", result.stdout)
        issues = [name for name, case in cases.items() if case[2] == "ISSUE"]
        self.assertEqual(targets[0].read_text(), "sample,nanopore\n" + "".join(f"{name},{reads}\n" for name in issues))
        for name, (assemblies, used, status, warnings) in cases.items():
            with self.subTest(name):
                sample = self.folder / self.sample_folder(name)
                row = read_row(sample / "4_quality_ont_assembly/assembly_status.tsv")
                self.assertEqual((row["flye_run"], row["status"]), (used, status))
                self.assertTrue(row["warnings"].startswith(warnings), row["warnings"])
                length = len(assemblies[int(used) - 1])
                self.assertEqual((row["assembly_bp"], row["contigs"]), (str(length), "1"))
                self.assertEqual(row["chromosome_pct"], str(round(100 * length / len(genome), 1)))
                self.assertEqual(row["gaps"], "1" if status == "ISSUE" else "0")
                # Long-read polishing and the read statistics are switched off.
                self.assertEqual((row["medaka_changes"], row["read_n50_bp"]), ("NA", "NA"))
                # A contig whose end and start do not belong together is not a complete circle, and is not rotated.
                is_open = warnings in (missing, not_closed)
                noncircular = (sample / "4_genome_rotation/noncircular_contigs.tsv").read_text()
                self.assertEqual("contig_1" in noncircular, is_open)
                self.assertEqual(row["chromosome_circular"], "no" if is_open else "yes")
                self.assertEqual(row["circular_contigs"], "0 of 1" if is_open else "1 of 1")
                contig = (sample / "4_quality_ont_assembly/coverage_per_contig.tsv").read_text().splitlines()[1]
                self.assertEqual(contig.split("\t")[-1], "N" if is_open else "Y")

    def test_contigs_that_contain_the_same_sequence(self):
        """Needs Conda. Installs the environments flye, mapping, bamtocov and tables if they do not exist yet."""
        chromosome, plasmid, other = self.bases(40000), self.bases(3000), self.bases(6000)
        contigs = {
            "contig_1": chromosome,
            "contig_2": plasmid * 2,
            "contig_3": other,
            "contig_4": other[1000:4000],
            "contig_5": chromosome[5000:8000],  # Circular, so it can be a real plasmid and is not reported.
            "contig_6": chromosome[20000:24000],
            "contig_7": chromosome[30000:32000] + self.bases(1000),  # A third is new, so it is not reported.
        }
        write_fastq(self.folder / "ont.fastq.gz", f"@read\n{chromosome[:10000]}\n+\n{'I' * 10000}\n")
        folder = self.folder / self.sample_folder("s0") / "2_flye_assembly_ont" / "run_1"
        self.write_flye_run(folder, chromosome, "Y")
        (folder / "assembly.fasta").write_text("".join(f">{name}\n{bases}\n" for name, bases in contigs.items()))
        with open(folder / "assembly_info.txt", "a") as handle:
            for name in list(contigs)[1:]:
                circular = "N" if name in ("contig_6", "contig_7") else "Y"
                handle.write(f"{name}\t{len(contigs[name])}\t50\t{circular}\n")
        table = self.sample_folder("s0") / "4_quality_ont_assembly" / "assembly_status.tsv"
        for plassembler, advice in (
            (False, "assemble the plasmids with --assemble_plasmids true"),
            (True, "use plasmids/s0_plasmids.fasta of Plassembler"),
        ):
            with self.subTest(plassembler=plassembler):
                self.configure("nanopore", READ_QUALITY=False, LONG_READ_POLISH=False, ROTATION=False,
                               coverage_cutoff=0, assemble_plasmids=plassembler)
                result = snakemake(self.folder, table, "--rerun-triggers", "mtime", "--forcerun", "assembly_status",
                                   "--use-conda", "--conda-prefix", CONDA_PREFIX)
                self.assertEqual(result.returncode, 0, result.stdout)
                row = read_row(self.folder / table)
                self.assertEqual(row["status"], "WARNING")
                self.assertEqual(
                    row["warnings"],
                    "Potential plasmid error: contig_2 (6000 bp) contains the same 3000 bp about 2.0 times; "
                    f"contig_4 (3000 bp) is also contained in contig_3. To correct it, {advice}, or use "
                    "autocycler-smk; Potential extra contig: contig_6 (4000 bp, 0x) is a copy of a part of the "
                    "chromosome (contig_1, 0x) and is not circular. Remove it if its read depth is clearly lower than "
                    "that of the chromosome",
                )

    def test_assembly_without_contigs(self):
        """Needs Conda. Installs the environments flye, mapping, bamtocov and tables if they do not exist yet."""
        genome = self.bases(20000)
        write_fastq(self.folder / "ont.fastq.gz", f"@read\n{genome}\n+\n{'I' * len(genome)}\n")
        self.write_flye_run(self.folder / self.sample_folder("s0") / "2_flye_assembly_ont" / "run_1", genome, "Y")
        self.configure("nanopore", READ_QUALITY=False, LONG_READ_POLISH=False, ROTATION=False, coverage_cutoff=5)
        table = self.sample_folder("s0") / "4_quality_ont_assembly" / "assembly_status.tsv"
        result = snakemake(self.folder, table, "--rerun-triggers", "mtime", "--use-conda",
                           "--conda-prefix", CONDA_PREFIX)
        self.assertEqual(result.returncode, 0, result.stdout)
        row = read_row(self.folder / table)
        self.assertEqual((row["status"], row["contigs"], row["contigs_removed"]), ("ISSUE", "0", "1"))
        self.assertTrue(row["warnings"].startswith("No contig is left after the assembly filter"), row["warnings"])

    def sample_folder(self, name):
        return Path("results") / "2_results_per_sample" / name

    def write_flye_run(self, folder, sequence, circular):
        """Write the files of a Flye run with one circular contig, or without contigs."""
        folder.mkdir(parents=True)
        (folder / "assembly.fasta").write_text(f">contig_1\n{sequence}\n" if sequence else "")
        (folder / "assembly_info.txt").write_text(
            f"#seq_name\tlength\tcov.\tcirc.\ncontig_1\t{len(sequence)}\t50\t{circular}\n" if sequence else ""
        )
        for name in ("assembly_graph.gfa", "flye.log"):
            (folder / name).touch()

    def test_large_medaka_insertion_is_left_out(self):
        """Needs Conda. Installs the environments flye, mapping and medaka if they do not exist yet."""
        draft = self.bases(40000)
        cases = {
            "large": (
                self.bases(3000), draft, "ISSUE",
                "Potential structural error: Medaka inserted 3000 bp into contig_1 at position",
            ),
            "small": (small := self.bases(30), draft[:20000] + small + draft[20000:], "OK", "none"),
        }
        for name, (block, expected, status, warnings) in cases.items():
            with self.subTest(name):
                fasta, row = self.check_medaka(draft, draft[:20000] + block + draft[20000:])
                self.assertEqual(fasta, expected)
                self.assertEqual(row["status"], status)
                self.assertTrue(row["warnings"].startswith(warnings), row["warnings"])
                self.assertEqual(row["medaka_changes"], "1")
                self.assertEqual(row["medaka_warning"], "yes" if status == "ISSUE" else "no")
                # The genome size is not needed for the workflow here.
                self.assertEqual(row["genome_size_bp"], "NA")

    def check_medaka(self, draft, polished):
        """Check the given result of Medaka. Return the sequence that is kept and the row with the status."""
        self.configure("nanopore", READ_QUALITY=False, coverage_cutoff=0)
        shutil.rmtree(self.folder / "results", ignore_errors=True)
        sample = self.sample_folder("s0")
        polishing, flye = sample / "3_polished_assembly", sample / "2_flye_assembly_ont"
        status = sample / "4_quality_ont_assembly" / "assembly_status.tsv"
        # The order matters: Snakemake runs Flye again if its files are newer than the genome.
        files = {
            flye / "flye_runs.tsv": "flye_run\tcontigs\tused\n1\t1\tyes\n",
            flye / "assembly_gaps.tsv": "contig\n",
            flye / "circular_contigs.tsv": f"contig\tlength\tclosed\ncontig_1\t{len(draft)}\tY\n",
            sample / "4_genome_rotation" / "s0.fasta": f">contig_1\n{draft}\n",
            polishing / "medaka_result.fasta": f">contig_1\n{polished}\n",
        }
        for path, text in files.items():
            (self.folder / path).parent.mkdir(parents=True, exist_ok=True)
            (self.folder / path).write_text(text)
        result = snakemake(
            self.folder, status, "--rerun-triggers", "mtime", "--use-conda", "--conda-prefix", CONDA_PREFIX,
        )
        self.assertEqual(result.returncode, 0, result.stdout)
        fasta = (self.folder / polishing / "assembly_medaka.fasta").read_text().splitlines()[1]
        return fasta, read_row(self.folder / status)

    def test_medaka_summary(self):
        """Needs Conda. Installs the environment tables if it does not exist yet."""
        self.configure("nanopore", samples=3, READ_QUALITY=False)
        header = ("contig\tstart\tend\tsubstitutions\tinsertions\tdeletions\tlargest_indel_bp\treplaced_bp\t"
                  "left_out_bp\twarning\n")
        regions = {
            "s0": ["contig_1\t10\t90\t3\t1\t2\t4\t0\t0\tno\n", "contig_2\t500\t500\t0\t1\t0\t3000\t0\t3000\tyes\n"],
            # This contig is not in the final assembly.
            "s1": ["contig_9\t5\t5\t1\t0\t0\t0\t0\t0\tno\n"],
            "s2": ["contig_1\t7\t7\t1\t0\t0\t0\t0\t0\tno\n"],
        }
        for sample, rows in regions.items():
            table = self.folder / f"results/2_results_per_sample/{sample}/3_polished_assembly/medaka_changes.tsv"
            table.parent.mkdir(parents=True)
            table.write_text(header + "".join(rows))
        results = Path("results") / "3_results_all_samples"
        (self.folder / results).mkdir()
        (self.folder / results / "coverage_per_contig.tsv").write_text(
            "sample\tcontig_nr\tmean_coverage\ns0\tcontig_1\t50\ns0\tcontig_2\t50\ns1\tcontig_1\t50\ns2\tcontig_1\t50\n"
        )
        regions["s1"] = []
        result = snakemake(
            self.folder, results / "medaka_summary.tsv", "--use-conda", "--conda-prefix", CONDA_PREFIX,
            "--allowed-rules", "sample_list", "collect_medaka_changes", "summarize_medaka_changes",
        )
        self.assertEqual(result.returncode, 0, result.stdout)
        self.assertEqual(
            (self.folder / results / "medaka_changes.tsv").read_text(),
            "sample\t" + header + "".join(f"{sample}\t{row}" for sample, rows in regions.items() for row in rows),
        )
        self.assertEqual(
            (self.folder / results / "medaka_summary.tsv").read_text().splitlines()[1:],
            ["s0\t3\t2\t2\t3000\t3000\t2\t1", "s1\t0\t0\t0\t0\t0\t0\t0", "s2\t1\t0\t0\t0\t0\t1\t0"],
        )

    def test_excel_file(self):
        """Needs Conda. Installs the environment excel if it does not exist yet."""
        tables = ["assembly_status", "assemblies_stats", "coverage_per_contig", "ont_reads_stats",
                  "medaka_summary", "medaka_changes", "plasmid_summary"]
        results = Path("results") / "3_results_all_samples"
        (self.folder / results).mkdir(parents=True)
        # The last column contains numbers. The names stay text, also if they look like numbers.
        content = "sample\tcontig\tvalue\n001\t1.10\t7\n12E3\t2\tNA\n"
        for name in tables:
            # The table of the plasmids is empty if no sample has plasmids.
            (self.folder / results / f"{name}.tsv").write_text("" if name == "plasmid_summary" else content)
        for settings, sheets in (
            ({"assemble_plasmids": True}, tables[:-1]),
            ({"READ_QUALITY": False, "LONG_READ_POLISH": False}, tables[:3]),
        ):
            with self.subTest(settings):
                self.configure("nanopore", **settings)
                excel = self.folder / results / "nanobacta_summary.xlsx"
                excel.unlink(missing_ok=True)
                result = snakemake(self.folder, results / excel.name, "--use-conda", "--conda-prefix", CONDA_PREFIX,
                                   "--allowed-rules", "excel_file")
                self.assertEqual(result.returncode, 0, result.stdout)
                with zipfile.ZipFile(excel) as file:
                    names = re.findall(r'<sheet [^>]*name="(\w+)"', file.read("xl/workbook.xml").decode())
                    cells = file.read("xl/worksheets/sheet1.xml").decode()
                self.assertEqual(names, sheets)
                self.assertEqual(call(["csvtk", "xlsx2csv", excel, "-T"], self.folder).stdout, content)
                self.assertEqual(re.findall(r'<c r="([ABC]2)"[^>]* t="n"', cells), ["C2"])

    def bases(self, length):
        self.rng = getattr(self, "rng", random.Random(2))
        return "".join(self.rng.choices("ACGT", k=length))

    def test_contig_filter(self):
        """Needs Conda. Installs the environments mapping and tables if they do not exist yet."""
        kept = ["chromosome rotated=True", "plasmid", "at_cutoff"]
        self.assertEqual(self.filter_contigs(coverage_cutoff=5, length_cutoff=500), kept)

    def test_cutoffs_apply_without_dcs_filter(self):
        kept = ["chromosome rotated=True", "dcs rotated=False", "dcs_dimer", "plasmid", "at_cutoff"]
        self.assertEqual(self.filter_contigs(clean_assemblies=False, coverage_cutoff=5, length_cutoff=500), kept)

    def test_all_contigs_can_be_kept(self):
        self.assertEqual(len(self.filter_contigs(clean_assemblies=False, coverage_cutoff=0)), 8)

    def test_filesystem_delay(self):
        """A result must be clearly newer than its input, also if the clocks of network storage differ."""
        self.filter_contigs(filesystem_delay=1)
        source = self.folder / "results/2_results_per_sample/s0/4_genome_clean/s0_highcov.fasta"
        final = self.folder / "results/3_results_all_samples/0_final_assembly/s0.fasta"
        self.assertGreaterEqual(final.stat().st_mtime - source.stat().st_mtime, 2)

    def filter_contigs(self, **settings):
        """Run the contig filter and return the headers of the final assembly."""
        rng = random.Random(1)
        dcs = "".join((ROOT / "workflow/data/DCS.fa").read_text().splitlines()[1:])

        def sequence(length):
            return "".join(rng.choices("ACGT", k=length))

        contigs = {
            "chromosome rotated=True": sequence(20000) + dcs + sequence(20000),
            "dcs rotated=False": dcs,
            "dcs_dimer": dcs + dcs,
            "plasmid": sequence(3000) + dcs[:600],
            "at_cutoff": sequence(2000),
            "low_coverage": sequence(2000),
            "short": sequence(400),
            "no_reads": sequence(2000),
        }
        self.configure("nanopore", READ_QUALITY=False, LONG_READ_POLISH=False, ROTATION=False, **settings)
        sample = self.folder / "results" / "2_results_per_sample" / "s0"
        assembly = sample / "2_flye_assembly_ont" / "flye_assembly.fasta"
        coverage = sample / "4_quality_ont_assembly" / "coverage_contig.tsv"
        for path in (assembly, coverage):
            path.parent.mkdir(parents=True)
        assembly.write_text("".join(f">{name}\n{bases}\n" for name, bases in contigs.items()))
        depth = {"at_cutoff": "5.0", "low_coverage": "4.9", "no_reads": "0.0"}
        names = [name.split()[0] for name in contigs]
        coverage.write_text(
            "sample\tcontig_nr\tmean_coverage\n" + "".join(f"s0\t{name}\t{depth.get(name, '50')}\n" for name in names)
        )

        final = "results/3_results_all_samples/0_final_assembly/s0.fasta"
        result = snakemake(
            self.folder, final, "--use-conda", "--conda-prefix", CONDA_PREFIX, "--allowed-rules",
            "map_contigs_to_dcs", "find_dcs_contigs", "clean_assemblies_from_dcs",
            "filter_assembly_for_coverage", "final_assembly",
        )
        self.assertEqual(result.returncode, 0, result.stdout)
        return [line[1:] for line in (self.folder / final).read_text().splitlines() if line.startswith(">")]


if __name__ == "__main__":
    unittest.main()
