"""Tests of the Snakemake workflow: planned jobs for different settings, and the contig filter."""

import random
import tempfile
import unittest
from pathlib import Path

import yaml
from helpers import CONDA_PREFIX, HEADER, ROOT, planned_jobs, snakemake, write_fastq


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

    def test_unknown_setting_is_rejected(self):
        self.configure("nanopore", use_polypolis=True)
        result = snakemake(self.folder, "-n")
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("use_polypolis", result.stdout)

    def test_contig_filter(self):
        """Needs Conda. Installs the environments mapping and tables if they do not exist yet."""
        kept = ["chromosome rotated=True", "plasmid", "at_cutoff"]
        self.assertEqual(self.filter_contigs(coverage_cutoff=5, length_cutoff=500), kept)

    def test_cutoffs_apply_without_dcs_filter(self):
        kept = ["chromosome rotated=True", "dcs rotated=False", "dcs_dimer", "plasmid", "at_cutoff"]
        self.assertEqual(self.filter_contigs(clean_assemblies=False, coverage_cutoff=5, length_cutoff=500), kept)

    def test_all_contigs_can_be_kept(self):
        self.assertEqual(len(self.filter_contigs(clean_assemblies=False, coverage_cutoff=0)), 8)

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
