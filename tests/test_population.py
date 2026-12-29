"""Population module configuration, plan building, CLI and packaging contracts."""

import io
import sys
import tempfile
import unittest
from contextlib import redirect_stdout
from pathlib import Path
from unittest.mock import Mock, patch

from omics_workflows import cli
from omics_workflows.common.arguments import argument_parser
from omics_workflows.common.resources import package_directory
from omics_workflows.common.workflow import ConfigError
from omics_workflows.population import runner


class PopulationTests(unittest.TestCase):
    def setUp(self):
        # unittest cleanup spans the complete test method.
        # pylint: disable-next=consider-using-with
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name)
        self.inputs = self.root / "inputs"
        self.inputs.mkdir()
        (self.inputs / "demo.vcf").write_text("##fileformat=VCFv4.2\n", encoding="utf-8")
        (self.inputs / "ref.fa.fai").write_text("Chr1\t1000\t6\t60\t61\n", encoding="utf-8")
        (self.inputs / "ref.gff3").write_text("##gff-version 3\n", encoding="utf-8")
        (self.inputs / "group.txt").write_text(
            "Sample\tGroup\nS1\tCultivated\nS2\tCultivated\nS3\tWild\n", encoding="utf-8"
        )
        (self.inputs / "three_groups.txt").write_text(
            "Sample\tGroup\nS1\tCultivated\nS2\tWild\nS3\tOther\n", encoding="utf-8"
        )
        self.run_dir = self.root / "run"

    def write_config(self, text=None):
        path = self.root / "config" / "population.yaml"
        path.parent.mkdir(exist_ok=True)
        if text is None:
            text = (
                "input_vcf: ../inputs/demo.vcf\n"
                "fai: ../inputs/ref.fa.fai\n"
                "gff: ../inputs/ref.gff3\n"
                "groups:\n  - file: ../inputs/group.txt\n"
                "structure_group: group\n"
            )
        path.write_text(text, encoding="utf-8")
        return path

    def resolve(self, text=None, cores=8, mem_mb=4096):
        with package_directory() as repository:
            return runner.resolve_config(self.write_config(text), repository, self.run_dir, cores, mem_mb)

    def test_resolve_builds_plan_with_resolved_paths_and_group_defaults(self):
        plan = self.resolve()
        self.assertEqual(plan["pop"], "demo")
        self.assertEqual(plan["outdir"], str(self.run_dir.resolve()))
        self.assertEqual(plan["input_vcf"], str((self.inputs / "demo.vcf").resolve()))
        self.assertEqual(plan["groups"][0]["name"], "group")
        self.assertEqual(plan["groups"][0]["aa"], "Cultivated")
        self.assertEqual(plan["groups"][0]["bb"], "Wild")
        self.assertEqual(plan["sample_order"], ["S1", "S2", "S3"])
        self.assertEqual(plan["budget"], {"cores": 8, "mem_mb": 4096})
        self.assertEqual(plan["target"], "all")
        self.assertEqual(plan["framework"]["workflow"], "population")
        self.assertIn("population/Snakefile", plan["code"])
        self.assertTrue(plan["plan_id"])
        self.assertFalse(self.run_dir.exists())

    def test_rule_cores_are_clamped_to_budget(self):
        plan = self.resolve(cores=2)
        self.assertEqual(plan["cores"]["qc_plink"], 2)
        self.assertEqual(plan["cores"]["prepare"], 1)
        self.assertEqual(self.resolve(cores=32)["cores"]["qc_plink"], 16)

    def test_legacy_outdir_and_cluster_fields_are_ignored_with_notice(self):
        text = (
            "outdir: /old/outdir\n"
            "cluster:\n  queue: c01\n"
            "input_vcf: ../inputs/demo.vcf\n"
            "fai: ../inputs/ref.fa.fai\n"
            "gff: ../inputs/ref.gff3\n"
            "groups:\n  - file: ../inputs/group.txt\n"
        )
        output = io.StringIO()
        with redirect_stdout(output):
            plan = self.resolve(text)
        self.assertIn("ignored config field(s): outdir, cluster", output.getvalue())
        self.assertEqual(plan["outdir"], str(self.run_dir.resolve()))

    def test_invalid_configuration_and_inputs_raise_config_error(self):
        base = (
            "input_vcf: ../inputs/demo.vcf\n"
            "fai: ../inputs/ref.fa.fai\n"
            "gff: ../inputs/ref.gff3\n"
        )
        cases = {
            "missing input_vcf": "fai: ../inputs/ref.fa.fai\ngff: ../inputs/ref.gff3\ngroups:\n  - ../inputs/group.txt\n",
            "missing input file": base.replace("demo.vcf", "absent.vcf") + "groups:\n  - ../inputs/group.txt\n",
            "unknown structure field": base + "groups:\n  - ../inputs/group.txt\nstructure:\n  bad_key: 1\n",
            "unknown cores entry": base + "groups:\n  - ../inputs/group.txt\ncores:\n  bad_rule: 2\n",
            "missing group file": base + "groups:\n  - ../inputs/absent.txt\n",
            "ambiguous aa/bb": base + "groups:\n  - ../inputs/three_groups.txt\n",
            "invalid aa/bb": base + "groups:\n  - file: ../inputs/group.txt\n    aa: X\n    bb: Y\n",
            "duplicate group names": base + "groups:\n  - ../inputs/group.txt\n  - ../inputs/group.txt\n",
            "unknown structure_group": base + "groups:\n  - ../inputs/group.txt\nstructure_group: other\n",
            "unknown include_groups": base
            + "groups:\n  - ../inputs/group.txt\nselection:\n  include_groups: [other]\n",
            "invalid admixture range": base
            + "groups:\n  - ../inputs/group.txt\nstructure:\n  admixture:\n    k_min: 5\n    k_max: 3\n",
            "invalid plot size": base
            + "groups:\n  - ../inputs/group.txt\nselection:\n  plot:\n    lab_size: 0\n",
        }
        for label, text in cases.items():
            with self.subTest(case=label), self.assertRaises(ConfigError):
                self.resolve(text)

    def test_group_mapping_form_and_relative_auxiliary_file_are_supported(self):
        text = (
            "input_vcf: ../inputs/demo.vcf\n"
            "fai: ../inputs/ref.fa.fai\n"
            "gff: ../inputs/ref.gff3\n"
            "groups:\n"
            "  all:\n"
            "    file: ../inputs/group.txt\n"
            "structure:\n"
            "  tree_admix:\n"
            "    group_file: ../inputs/group.txt\n"
        )
        plan = self.resolve(text)
        self.assertEqual(plan["groups"][0]["name"], "all")
        self.assertEqual(
            plan["structure"]["tree_admix"]["group_file"], str((self.inputs / "group.txt").resolve())
        )

    def test_cli_help_describes_every_parameter_type(self):
        parsers = []

        def capture(*args, **kwargs):
            parser = argument_parser(*args, **kwargs)
            parsers.append(parser)
            return parser

        output = io.StringIO()
        with (
            patch.object(runner, "argument_parser", side_effect=capture),
            patch.object(sys, "argv", ["population", "--help"]),
            redirect_stdout(output),
        ):
            with self.assertRaises(SystemExit) as status:
                runner.main()
        self.assertEqual(status.exception.code, 0)
        self.assertEqual(len(parsers), 1)
        for action in parsers[0]._actions:  # pylint: disable=protected-access
            self.assertIn("类型：", action.help, action.dest)
            if action.required:
                self.assertIn("必填", action.help, action.dest)
            for option in action.option_strings:
                self.assertIn(option, output.getvalue())

    def test_check_and_profile_passthrough_use_common_launcher(self):
        snakemake = self.root / "bin" / "snakemake"
        snakemake.parent.mkdir()
        snakemake.write_text("#!/bin/sh\n", encoding="utf-8")
        profile = self.root / "profile.yaml"
        profile.write_text("executor: local\n", encoding="utf-8")
        config = self.write_config()
        arguments = [
            "--config",
            str(config),
            "--run-dir",
            str(self.run_dir),
            "--cores",
            "8",
            "--mem-mb",
            "4096",
            "--profile",
            str(profile),
        ]
        with patch.object(sys, "prefix", str(self.root)):
            output = io.StringIO()
            with (
                patch.object(runner.workflow, "execute_workflow", return_value=0) as launch,
                redirect_stdout(output),
            ):
                self.assertEqual(runner.main(arguments + ["--check"]), 0)
            launch.assert_not_called()
            self.assertIn("PRECHECK PASS", output.getvalue())
            with patch.object(runner.workflow, "execute_workflow", return_value=0) as launch:
                self.assertEqual(runner.main(arguments + ["--dry-run"]), 0)
        launch.assert_called_once()
        call = launch.call_args.args
        self.assertEqual(call[2], "all")
        self.assertTrue(call[4])
        self.assertEqual(call[5], profile)

    def test_package_resources_and_cli_registration(self):
        with package_directory() as package:
            population = package / "population"
            self.assertTrue((population / "Snakefile").is_file())
            self.assertTrue((population / "defaults.yaml").is_file())
            self.assertTrue((population / "examples" / "config.yaml").is_file())
            scripts = list((population / "scripts").glob("*"))
            self.assertEqual(len(scripts), 18)
        self.assertEqual(cli.WORKFLOWS["population"][0], "omics_workflows.population.runner")
        output = io.StringIO()
        with patch.object(cli.importlib, "import_module") as load, redirect_stdout(output):
            self.assertEqual(cli.main(["list"]), 0)
        load.assert_not_called()
        self.assertIn("population", output.getvalue())


if __name__ == "__main__":
    unittest.main()
