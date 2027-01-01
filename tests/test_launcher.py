"""Tests of the nanobacta command. They write the configuration, but start no analysis."""

import re
import tempfile
import unittest
from pathlib import Path

import yaml
from helpers import HEADER, ROOT, call, nanobacta, write_fastq


class LauncherTest(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.folder = Path(temporary.name)
        self.ont, self.r1, self.r2 = (
            write_fastq(self.folder / f"{name}.fastq.gz") for name in ("ont", "r1", "r2")
        )

    def config(self, *arguments):
        result = nanobacta(self.folder, "-o", "out", *arguments)
        self.assertEqual(result.returncode, 0, result.stdout)
        return yaml.safe_load((self.folder / "out" / "config.yaml").read_text())

    def assert_rejected(self, message, *arguments):
        result = nanobacta(self.folder, "-o", "out", *arguments)
        self.assertNotEqual(result.returncode, 0, result.stdout)
        self.assertIn(message, result.stdout)

    def sheet(self, *rows):
        path = self.folder / "sheet.csv"
        path.write_text(HEADER + "".join(f"{row}\n" for row in rows))
        return ["-i", path, "-f", "csv"]

    def test_defaults_are_the_same_everywhere(self):
        documented = yaml.safe_load((ROOT / "config" / "config.yaml").read_text())
        schema = yaml.safe_load((ROOT / "workflow/schemas/config.schema.yaml").read_text())
        self.assertEqual(
            documented,
            {name: entry["default"] for name, entry in schema["properties"].items() if "default" in entry},
        )
        written = self.config("-l", self.ont, "-1", self.r1, "-2", self.r2)
        for name in ("working_dir", "samples"):
            del documented[name], written[name]
        for name in ("threads", "conda_prefix", "snakemake_args", "filesystem_delay"):
            self.assertIsNone(documented.pop(name))
        self.assertEqual(written.pop("filesystem_delay"), 0)
        self.assertEqual(written, documented)

    def test_version_is_the_same_everywhere(self):
        version = (ROOT / "VERSION").read_text().strip()
        for name, text in {
            "CITATION.cff": f"version: {version}\n",
            "CHANGELOG.md": f"## [{version}]",
            "pixi.toml": f'version = "{version}"\n',
        }.items():
            self.assertIn(text, (ROOT / name).read_text(), name)

    def test_nanopore_sample_has_no_short_read_polishing(self):
        self.assertFalse(self.config("-l", self.ont)["SHORT_READ_POLISH"])

    def test_tool_arguments_keep_special_characters(self):
        arguments = "-i 2 --note 'a: b' # \"c\""
        self.assertEqual(self.config("-l", self.ont, "--flye_args", arguments)["flye_args"], arguments)

    def test_database_path_is_absolute(self):
        (self.folder / "db").mkdir()
        config = self.config("-l", self.ont, "--assemble_plasmids", "true", "--plassembler_db", "db")
        self.assertEqual(config["plassembler_db"], str((self.folder / "db").resolve()))
        self.assert_rejected("does not exist", "-l", self.ont, "-w", "--plassembler_db", "missing")

    def test_wrong_options(self):
        self.assert_rejected("Unexpected argument: 'extra'", "-l", self.ont, "extra", "--min_len", "500")
        self.assert_rejected("1 or more", "-l", self.ont, "--polypolish_iteration", "0")
        self.assert_rejected("Unknown option", "-l", self.ont, "--unknown")

    def test_failed_command_does_not_save_the_conda_prefix(self):
        self.assert_rejected("does not exist", "--conda-prefix", "elsewhere", "-l", "missing.fastq.gz")
        self.assertIsNone(yaml.safe_load((self.folder / "home" / "defaults.yaml").read_text())["conda_prefix"])

    def test_genome_size(self):
        self.assertEqual(self.config("-l", self.ont, "--genome_size", "4.8Mb")["genome_size"], 4800000)
        self.assert_rejected("write 5m or 5000000", "-l", self.ont, "--genome_size", "5")
        self.assert_rejected("Invalid value 'large'", "-l", self.ont, "--genome_size", "large")

    def samples(self, *arguments):
        """Return the rows of the sample sheet that the command writes for the workflow."""
        table = self.config("-w", *arguments)["samples"]
        return Path(table).read_text().splitlines()[1:]

    def test_incomplete_sample_sheets(self):
        nanopore = [f"a,nanopore,{self.ont},,,"]
        hybrid = [f"a,hybrid,{self.ont},{self.r1},{self.r2},"]
        for description, text, expected in (
            ("no Illumina columns", f"sample,data_type,nanopore\na,nanopore,{self.ont}\n", nanopore),
            ("row without its last cells", f"{HEADER}a,nanopore,{self.ont}\n", nanopore),
            ("capital letters and spaces", f"Sample, Data Type,NANOPORE\na , Nanopore,{self.ont}\n\n", nanopore),
            ("tabs", f"sample\tdata_type\tnanopore\na\tnanopore\t{self.ont}\n", nanopore),
            ("relative path", "sample,data_type,nanopore\na,nanopore,ont.fastq.gz\n", nanopore),
            (
                "other order, additional column, semicolons, Windows line ends",
                "\ufeffillumina_read2;species;illumina_read1;nanopore;data_type;sample\r\n"
                f"{self.r2};E. coli;{self.r1};{self.ont};hybrid;a\r\n",
                hybrid,
            ),
        ):
            with self.subTest(description):
                sheet = self.folder / "sheet.csv"
                sheet.write_text(text)
                self.assertEqual(self.samples("-i", sheet), expected)

    def test_paths_relative_to_the_sheet(self):
        (self.folder / "project").mkdir()
        reads = write_fastq(self.folder / "project" / "reads.fastq.gz")
        sheet = self.folder / "project" / "sheet.csv"
        sheet.write_text("sample,data_type,nanopore\na,nanopore,reads.fastq.gz\n")
        self.assertEqual(self.samples("-i", sheet), [f"a,nanopore,{reads},,,"])

    def test_excel_sheet(self):
        sheet, excel = self.folder / "sheet.csv", self.folder / "sheet.xlsx"
        sheet.write_text(f"sample,data_type,nanopore\na,nanopore,{self.ont}\n")
        self.assertEqual(call(["csvtk", "csv2xlsx", sheet, "-o", excel], self.folder).returncode, 0)
        self.assertEqual(self.samples("-i", excel, "-f", "excel"), [f"a,nanopore,{self.ont},,,"])

    def test_genome_size_in_the_sample_sheet(self):
        sheet = self.folder / "sheet.csv"
        rows = [f"{name},nanopore,{self.ont},{size}\n" for name, size in (("a", "5000000"), ("b", "2.3m"), ("c", ""))]
        sheet.write_text("sample,data_type,nanopore,Genome size\n" + "".join(rows))
        self.assertEqual([row.split(",")[-1] for row in self.samples("-i", sheet)], ["5000000", "2300000", ""])
        for size, message in (("large", "genome_size is 'large', but must be a number"), ("5", "only 5 bases")):
            sheet.write_text(f"sample,data_type,nanopore,genome_size\na,nanopore,{self.ont},{size}\n")
            self.assert_rejected(message, "-i", sheet, "-w")

    def test_wrong_sample_sheets(self):
        ont, r1, r2 = self.ont, self.r1, self.r2
        for message, rows in {
            "Line 2, sample 'a/b': the sample name is invalid": [f"a/b,nanopore,{ont},,"],
            "must not consist of digits only": [f"2024,nanopore,{ont},,"],
            "the name is already used in line 2": [f"a,nanopore,{ont},,"] * 2,
            "contains nanopore and hybrid samples": [f"a,nanopore,{ont},,", f"b,hybrid,{ont},{r1},{r2}"],
            "data_type is 'illumina'": [f"a,illumina,{ont},,"],
            "illumina_read2 is empty, but a hybrid sample needs it": [f"a,hybrid,{ont},{r1},"],
            "illumina_read1 and illumina_read2 are the same file": [f"a,hybrid,{ont},{r1},{r1}"],
            "nanopore: the file does not exist": ["a,nanopore,missing.fastq.gz,,"],
        }.items():
            with self.subTest(message):
                self.assert_rejected(message, *self.sheet(*rows))

    def test_all_problems_of_a_sheet_are_reported(self):
        sheet = self.folder / "sheet.csv"
        sheet.write_text(f"sample,data_type,nanopore\na,hybrid,{self.ont}\nb,hybrid,/missing.fastq.gz\n")
        result = nanobacta(self.folder, "-i", sheet, "-o", "out")
        for message in (
            "The column 'illumina_read1' is missing",
            "The column 'illumina_read2' is missing",
            "Columns found: [sample] [data_type] [nanopore]",
            "What is needed:",
        ):
            self.assertIn(message, result.stdout)
        self.assertFalse((self.folder / "out").exists())

    def test_uncompressed_reads(self):
        reads = write_fastq(self.folder / "reads.fastq")
        self.assertEqual(self.samples("-l", reads), [f"sample,nanopore,{reads},,,"])

    def test_paths_with_spaces(self):
        self.assert_rejected("must not contain spaces", "-l", self.ont, "-o", "my results")
        self.assertFalse((self.folder / "my results").exists())
        reads = write_fastq(self.folder / "my reads.fastq.gz")
        self.assert_rejected("must not contain spaces", "-l", reads)

    def config_file(self, text):
        (self.folder / "project").mkdir(exist_ok=True)
        path = self.folder / "project" / "settings.yaml"
        path.write_text(text)
        return ["--config-file", path]

    def test_config_file(self):
        arguments = self.config_file("samples: sheet.csv\nlength_cutoff: 500\nflye_args: '-i 2 # note'\nROTATION: false\n")
        (self.folder / "project" / "sheet.csv").write_text(f"sample,data_type,nanopore\na,nanopore,{self.ont}\n")
        config = self.config(*arguments)
        self.assertEqual((config["length_cutoff"], config["flye_args"], config["ROTATION"]), (500, "-i 2 # note", False))
        self.assertEqual(Path(config["samples"]).read_text().splitlines()[1:], [f"a,nanopore,{self.ont},,,"])
        # Options replace the values of the file, also if they come first.
        config = self.config("-w", "--min_len", "900", *arguments, "-l", self.ont, "-n", "b")
        self.assertEqual((config["length_cutoff"], config["ROTATION"]), (900, False))
        self.assertIn(f"b,nanopore,{self.ont}", Path(config["samples"]).read_text())

    def test_written_config_can_be_used_again(self):
        first = self.config("-l", self.ont, "--min_len", "500", "--genome_size", "5m")
        again = self.config("-w", "--config-file", self.folder / "out" / "config.yaml")
        del first["samples"], again["samples"]
        self.assertEqual(first, again)

    def test_defaults_of_the_computer(self):
        defaults = self.folder / "home" / "defaults.yaml"
        self.assertEqual(self.config("-l", self.ont)["filesystem_delay"], 0)
        self.assertEqual(yaml.safe_load(defaults.read_text()), {"filesystem_delay": 0, "conda_prefix": None})
        self.assertIn(str(defaults), call([ROOT / "bin" / "nanobacta", "--help"], self.folder).stdout)
        # The file is not changed by later runs. A settings file replaces its value.
        defaults.write_text("filesystem_delay: 1.5\nconda_prefix: null\n")
        self.assertEqual(self.config("-w", "-l", self.ont)["filesystem_delay"], 1.5)
        self.assertEqual(self.config("-w", "-l", self.ont, *self.config_file("filesystem_delay: null\n"))["filesystem_delay"], 1.5)
        settings = self.config_file("filesystem_delay: 2\n")
        self.assertEqual(self.config("-w", "-l", self.ont, *settings)["filesystem_delay"], 2)
        self.assertEqual(defaults.read_text(), "filesystem_delay: 1.5\nconda_prefix: null\n")
        for text, message in {
            "filesystem_delay: one\n": "filesystem_delay is 'one', but must be a number",
            "filesystem_delay: -1\n": "filesystem_delay is -1, but must be 0 or more",
            "threads: 4\n": "This file can only contain: filesystem_delay, conda_prefix",
            "conda_prefix: tools\n": "must be a full path, but it is 'tools'",
        }.items():
            defaults.write_text(text)
            self.assert_rejected(message, "-w", "-l", self.ont)

    def conda_prefix(self, *arguments):
        """Return the folder of the Conda environments in the Snakemake command that the nanobacta command shows."""
        result = nanobacta(self.folder, "-o", "out", "-w", "-l", self.ont, *arguments)
        self.assertEqual(result.returncode, 0, result.stdout)
        command = result.stdout.split("run the below command:")[1]
        return re.search(r"--conda-prefix (\S+)", command).group(1)

    def test_conda_prefix_is_saved_in_the_defaults_of_the_computer(self):
        defaults = self.folder / "home" / "defaults.yaml"
        standard, first, second = (str(folder.resolve()) for folder in (
            ROOT / "condaenvs", self.folder / "first", self.folder / "second"))
        self.assertEqual(self.conda_prefix(), standard)
        # The option changes only its own line, and the next run uses the same folder.
        text = defaults.read_text()
        self.assertEqual(self.conda_prefix("--conda-prefix", "first"), first)
        self.assertEqual(defaults.read_text(), text.replace("conda_prefix: null", f"conda_prefix: '{first}'"))
        self.assertEqual(self.conda_prefix(), first)
        self.assertEqual(self.conda_prefix(*self.config_file(f"conda_prefix: {second}\n")), second)
        self.assertEqual(self.conda_prefix(), second)
        defaults.write_text(text)
        self.assertEqual(self.conda_prefix(), standard)

    def test_conda_prefix_of_earlier_versions(self):
        """Earlier versions saved the folder in ~/.config/nanobacta/config."""
        defaults, old = self.folder / "home" / "defaults.yaml", self.folder / "xdg" / "nanobacta" / "config"
        for folder in (defaults.parent, old.parent):
            folder.mkdir(parents=True)
        for content, expected in (("/envs/my\\ tools", "/envs/my tools"), (ROOT / "condaenvs", None)):
            with self.subTest(content):
                old.write_text(f"CONDAENVS={content}\n")
                defaults.write_text("filesystem_delay: 1")  # Without a line end.
                call([ROOT / "bin" / "nanobacta", "--help"], self.folder)
                self.assertEqual(
                    yaml.safe_load(defaults.read_text()), {"filesystem_delay": 1, "conda_prefix": expected}
                )

    def test_wrong_config_files(self):
        result = nanobacta(self.folder, *self.config_file("use_filtlon: true\nuse_porechop: 'yes'\nthreads: 0\n"))
        self.assertNotEqual(result.returncode, 0)
        for message in (
            "'use_filtlon' is not a setting. Did you mean 'use_filtlong'?",
            "use_porechop is 'yes', but must be true or false",
            "threads is 0, but must be 1 or more",
        ):
            self.assertIn(message, result.stdout)
        self.assert_rejected("not correct YAML", *self.config_file("a: b: c\n"))
        self.assert_rejected("No samples were given", *self.config_file("length_cutoff: 500\n"))


if __name__ == "__main__":
    unittest.main()
