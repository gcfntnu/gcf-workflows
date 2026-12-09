"""Check the database arguments of the metagenome entry point on a synthetic project."""

import os
import shlex
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import yaml


ROOT = Path(__file__).resolve().parents[2]
FIXTURE = ROOT / "metagenome/.tests"
DATABASE = "refs/panel v1"
INDEX = ("hash.k2d", "opts.k2d", "taxo.k2d")
DISTRIBUTION = "database150mers.kmer_distrib"


class ProjectDatabaseTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.work = Path(temp.name)
        self.settings = yaml.safe_load((FIXTURE / "config.yaml").read_text())
        shutil.copytree(FIXTURE / "data", self.work / "data")
        shutil.copytree(FIXTURE / "pep", self.work / "pep")
        (self.work / "Snakefile").write_text(
            'pepfile: "pep/pep_config.yaml"\nconfigfile: "config.yaml"\n'
            f'include: {str(ROOT / "metagenome/metagenome.smk")!r}\n'
        )
        self.db = self.work / DATABASE
        self.db.mkdir(parents=True)
        for filename in (*INDEX, DISTRIBUTION):
            (self.db / filename).touch()

    def plan(self, target, *options):
        (self.work / "config.yaml").write_text(yaml.safe_dump(self.settings))
        return subprocess.run(
            [sys.executable, "-m", "snakemake", "-n", "-p", "--cores", "1", *options, target],
            cwd=self.work, env={k: v for k, v in os.environ.items() if not k.startswith("GCF_")},
            stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, timeout=60,
        )

    def test_reporting_commands_use_project_database(self):
        self.settings["ref_dir"] = DATABASE
        for provider in ("langmead", "ncbi_16s"):
            with self.subTest(provider=provider):
                self.settings["db"].update(reference_db=provider, **{provider: {"release": None}})
                result = self.plan("multiqc_report")
                self.assertEqual(result.returncode, 0, result.stdout)
                for marker, flag in (("Shell command: kraken2 ", "--db"), ("run_bracken.py -d ", "-d")):
                    commands = [shlex.split(line) for line in result.stdout.splitlines() if marker in line]
                    self.assertEqual(len(commands), len(self.settings["samples"]), result.stdout)
                    for command in commands:
                        self.assertEqual(command[command.index(flag) + 1], DATABASE)
                self.assertNotIn("rule langmead_kraken_prebuild:", result.stdout)
                self.assertNotIn("rule ncbi_16s_kraken_build:", result.stdout)

    def test_forced_report_treats_explicit_managed_path_as_supplied_input(self):
        managed = "data/ext/langmead/release-20260626/metagenome/k2_pluspf"
        shutil.copytree(self.db, self.work / managed)
        self.settings["ref_dir"] = managed
        result = self.plan("multiqc_report", "--forceall")
        self.assertEqual(result.returncode, 0, result.stdout)
        self.assertIn(f"kraken2 --db {managed} ", result.stdout)
        self.assertNotIn("rule langmead_kraken_prebuild:", result.stdout)

    def test_missing_database_input_names_its_path(self):
        self.settings["ref_dir"] = DATABASE
        for filename in (*INDEX, DISTRIBUTION):
            with self.subTest(filename=filename):
                (self.db / filename).unlink()
                result = self.plan("multiqc_report")
                self.assertNotEqual(result.returncode, 0, result.stdout)
                self.assertIn("MissingInputException", result.stdout)
                self.assertIn(f"{DATABASE}/{filename}", result.stdout)
                (self.db / filename).touch()

    def test_empty_or_unset_directory_uses_managed_database(self):
        for project in (None, "", "absent"):
            with self.subTest(project=project):
                if project == "absent":
                    self.settings.pop("ref_dir", None)
                else:
                    self.settings["ref_dir"] = project
                result = self.plan("multiqc_report")
                self.assertEqual(result.returncode, 0, result.stdout)
                self.assertIn("rule langmead_kraken_prebuild:", result.stdout)
                self.assertIn("kraken2 --db /dev/shm/langmead/release-20260626/metagenome/k2_pluspf ", result.stdout)
