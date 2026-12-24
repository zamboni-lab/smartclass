"""Tests for the smartclass Click CLI."""

from __future__ import annotations

import logging
import os
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import polars
from click.testing import CliRunner

from smartclass.chem.classification import search_classes
from smartclass.cli import DEFAULT_CLASS_QUERY_BATCH
from smartclass.cli import main as cli_main
from smartclass.config import reset_config


class TestCli(unittest.TestCase):
    """Test all CLI subcommands, verbosity modes, and error handling."""

    def setUp(self) -> None:
        reset_config()

    def tearDown(self) -> None:
        reset_config()

    def test_verbosity_levels_and_env_log_level(self) -> None:
        """Group-level -v, -vv, default, and SMARTCLASS_LOG_LEVEL configure logger."""
        runner = CliRunner()
        pkg_logger = logging.getLogger("smartclass")

        res_default = runner.invoke(cli_main, ["loadpkgdata"])
        self.assertEqual(res_default.exit_code, 0, res_default.output)
        self.assertEqual(pkg_logger.level, logging.WARNING)

        res_v = runner.invoke(cli_main, ["-v", "loadpkgdata"])
        self.assertEqual(res_v.exit_code, 0, res_v.output)
        self.assertEqual(pkg_logger.level, logging.INFO)

        res_vv = runner.invoke(cli_main, ["-vv", "loadpkgdata"])
        self.assertEqual(res_vv.exit_code, 0, res_vv.output)
        self.assertEqual(pkg_logger.level, logging.DEBUG)

        with patch.dict(os.environ, {"SMARTCLASS_LOG_LEVEL": "DEBUG"}):
            reset_config()
            res_env = runner.invoke(cli_main, ["loadpkgdata"])
            self.assertEqual(res_env.exit_code, 0, res_env.output)
            self.assertEqual(pkg_logger.level, logging.DEBUG)

    def test_loadpkgdata_outputs_expected_tables(self) -> None:
        """loadpkgdata displays all three bundled package datasets."""
        runner = CliRunner()
        res = runner.invoke(cli_main, ["loadpkgdata"])
        self.assertEqual(res.exit_code, 0, res.output)
        self.assertIn("=== Chemical Classes ===", res.output)
        self.assertIn("=== Mappings ===", res.output)
        self.assertIn("=== MIA Data ===", res.output)
        self.assertIn("class_id", res.output)
        self.assertIn("class_smarts", res.output)

    def test_getlatestchembl_defaults_and_overrides(self) -> None:
        """getlatestchembl forwards config defaults and explicit CLI overrides."""
        runner = CliRunner()
        with patch("smartclass.resources.chembl.get_latest_chembl") as mock_get:
            res_default = runner.invoke(cli_main, ["getlatestchembl"])
            self.assertEqual(res_default.exit_code, 0, res_default.output)
            self.assertIn("Downloading and processing ChEMBL...", res_default.output)
            self.assertIn("ChEMBL processing complete.", res_default.output)
            mock_get.assert_called_once_with(
                fp_len=2048,
                max_atoms=50,
                report_interval=50000,
                tautomer_fingerprints=True,
            )

        with patch("smartclass.resources.chembl.get_latest_chembl") as mock_get:
            res_override = runner.invoke(
                cli_main,
                [
                    "getlatestchembl",
                    "-f",
                    "1024",
                    "-m",
                    "30",
                    "-r",
                    "100",
                    "--no-tautomer-fingerprints",
                ],
            )
            self.assertEqual(res_override.exit_code, 0, res_override.output)
            mock_get.assert_called_once_with(
                fp_len=1024,
                max_atoms=30,
                report_interval=100,
                tautomer_fingerprints=False,
            )

    def test_querywikidata_default_batch_and_single_query_modes(self) -> None:
        """querywikidata runs default 5-query batch and validates single-query args."""
        runner = CliRunner()
        prev_cwd = Path.cwd()
        with (
            tempfile.TemporaryDirectory() as isolated_dir,
            patch("smartclass.resources.wikidata.query_wikidata") as mock_query,
        ):
            os.chdir(isolated_dir)
            try:
                res_batch = runner.invoke(cli_main, ["querywikidata"])
                self.assertEqual(res_batch.exit_code, 0, res_batch.output)
                self.assertEqual(mock_query.call_count, len(DEFAULT_CLASS_QUERY_BATCH))
                self.assertTrue(Path("scratch").is_dir())
                self.assertEqual(
                    res_batch.output.count("Results saved to:"),
                    len(DEFAULT_CLASS_QUERY_BATCH),
                )
                for call, (query_name, out_path) in zip(
                    mock_query.call_args_list,
                    DEFAULT_CLASS_QUERY_BATCH,
                    strict=True,
                ):
                    self.assertTrue(call.args[0].endswith(query_name))
                    self.assertEqual(call.args[1], str(out_path))
                    self.assertIs(call.args[2], True)
                    self.assertIsNone(call.args[3])
                    self.assertEqual(call.args[4], "https://query.wikidata.org/sparql")
            finally:
                os.chdir(prev_cwd)

        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            rq = tmp / "q.rq"
            rq.write_text("SELECT * WHERE {}", encoding="utf-8")
            nested_out = tmp / "nested" / "out.tsv"

            res_only_q = runner.invoke(cli_main, ["querywikidata", "-q", str(rq)])
            self.assertNotEqual(res_only_q.exit_code, 0)
            self.assertIn("Provide both --query and --output", res_only_q.output)

            res_only_o = runner.invoke(
                cli_main,
                ["querywikidata", "-o", str(nested_out)],
            )
            self.assertNotEqual(res_only_o.exit_code, 0)
            self.assertIn("Provide both --query and --output", res_only_o.output)

            res_missing = runner.invoke(
                cli_main,
                ["querywikidata", "-q", str(tmp / "nope.rq"), "-o", str(nested_out)],
            )
            self.assertNotEqual(res_missing.exit_code, 0)
            self.assertIn("Query file not found", res_missing.output)

            res_dir = runner.invoke(
                cli_main,
                ["querywikidata", "-q", str(tmp), "-o", str(nested_out)],
            )
            self.assertNotEqual(res_dir.exit_code, 0)
            self.assertIn("Query file not found", res_dir.output)

            with patch("smartclass.resources.wikidata.query_wikidata") as mock_query:
                res_ok = runner.invoke(
                    cli_main,
                    [
                        "querywikidata",
                        "-q",
                        str(rq),
                        "-o",
                        str(nested_out),
                        "--keep-prefix",
                        "-t",
                        "transform_smiles_to_mass",
                        "-u",
                        "https://custom.example/sparql",
                    ],
                )
                self.assertEqual(res_ok.exit_code, 0, res_ok.output)
                self.assertTrue(nested_out.parent.is_dir())
                self.assertIn(f"Results saved to: {nested_out}", res_ok.output)
                mock_query.assert_called_once_with(
                    str(rq),
                    str(nested_out),
                    False,
                    "transform_smiles_to_mass",
                    "https://custom.example/sparql",
                )

    def test_searchclasses_requires_input(self) -> None:
        """searchclasses rejects invocation without --smiles or --input-smiles."""
        runner = CliRunner()
        res = runner.invoke(cli_main, ["searchclasses"])
        self.assertNotEqual(res.exit_code, 0)
        self.assertIn("Must provide either --smiles or --input-smiles", res.output)

    def test_searchclasses_all_sources_modes(self) -> None:
        """searchclasses-all-sources handles missing input, 0 matches, and combined export."""
        runner = CliRunner()
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            smarts_tsv = tmp / "smarts.tsv"
            smiles_tsv = tmp / "smiles.tsv"
            cxsmiles_tsv = tmp / "cxsmiles.tsv"
            smarts_tsv.write_text(
                "class\tstructure\nalcohol_smarts\t[CX4][OX2H]\n",
                encoding="utf-8",
            )
            smiles_tsv.write_text(
                "class\tstructure\nethanol_smiles\tCCO\n",
                encoding="utf-8",
            )
            cxsmiles_tsv.write_text(
                "class\tstructure\nethanol_cx\tCCO\n",
                encoding="utf-8",
            )
            out_dir = tmp / "all_out"

            res_no_input = runner.invoke(
                cli_main,
                [
                    "searchclasses-all-sources",
                    "--classes-smarts-file",
                    str(smarts_tsv),
                    "--classes-smiles-file",
                    str(smiles_tsv),
                    "--classes-cxsmiles-file",
                    str(cxsmiles_tsv),
                ],
            )
            self.assertNotEqual(res_no_input.exit_code, 0)
            self.assertIn(
                "Must provide either --smiles or --input-smiles",
                res_no_input.output,
            )

            res_zero = runner.invoke(
                cli_main,
                [
                    "searchclasses-all-sources",
                    "--classes-smarts-file",
                    str(smarts_tsv),
                    "--classes-smiles-file",
                    str(smiles_tsv),
                    "--classes-cxsmiles-file",
                    str(cxsmiles_tsv),
                    "--no-hierarchy",
                    "-s",
                    "[He]",
                    "--output-dir",
                    str(out_dir),
                ],
            )
            self.assertEqual(res_zero.exit_code, 0, res_zero.output)
            self.assertIn("Found 0 combined matches", res_zero.output)
            self.assertFalse(out_dir.exists())

            res_match = runner.invoke(
                cli_main,
                [
                    "searchclasses-all-sources",
                    "--classes-smarts-file",
                    str(smarts_tsv),
                    "--classes-smiles-file",
                    str(smiles_tsv),
                    "--classes-cxsmiles-file",
                    str(cxsmiles_tsv),
                    "--no-hierarchy",
                    "-s",
                    "CCO",
                    "--output-dir",
                    str(out_dir),
                ],
            )
            self.assertEqual(res_match.exit_code, 0, res_match.output)
            self.assertIn(
                "Found 3 combined matches across all class sources.",
                res_match.output,
            )
            exported_files = sorted(out_dir.glob("results_all_sources*.tsv"))
            self.assertTrue(exported_files)
            df = polars.read_csv(exported_files[0], separator="\t")
            self.assertEqual(
                set(df["class_source"].to_list()),
                {"smarts", "smiles", "cxsmiles"},
            )

    def test_searchclasses_all_sources_uses_isomeric_classes_and_clears_stale_files(
        self,
    ) -> None:
        """Isomeric SMILES classes are searched; a run without hits leaves no old file."""
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            args = ["searchclasses-all-sources", "--no-hierarchy"]
            for source, pattern in (
                ("smarts", "[Pt]"),
                ("smiles", "[Pt]"),
                ("cxsmiles", "[Pt]"),
                ("smiles-isomeric", "C[C@H](N)C(=O)O"),
            ):
                path = tmp / f"{source}.tsv"
                path.write_text(f"class\tstructure\n{source}\t{pattern}\n")
                args += [f"--classes-{source}-file", str(path)]
            args += ["--output-dir", str(tmp)]
            out = tmp / "results_all_sources_by_class.tsv"
            res = CliRunner().invoke(cli_main, [*args, "-s", "C[C@H](N)C(=O)O"])
            self.assertEqual(res.exit_code, 0, res.output)
            df = polars.read_csv(out, separator="\t")
            self.assertEqual(df["class_source"].to_list(), ["smiles_isomeric"])

            res = CliRunner().invoke(cli_main, [*args, "-s", "C[C@@H](N)C(=O)O"])
            self.assertEqual(res.exit_code, 0, res.output)
            self.assertFalse(out.exists())

            stale = tmp / "results_by_class.tsv"
            stale.write_text("class_id\nold\n")
            search_classes(smiles="not_a_smiles", output_dir=tmp)
            self.assertFalse(stale.exists())

    def test_querywikidata_without_results_is_not_reported_as_saved(self) -> None:
        """An empty query removes the outdated output and says so."""
        with (
            tempfile.TemporaryDirectory() as tmpdir,
            patch(
                "smartclass.resources.wikidata.query_wikidata.get_request",
                return_value=[],
            ),
        ):
            tmp = Path(tmpdir)
            query, out = tmp / "q.rq", tmp / "out.tsv"
            query.write_text("SELECT * WHERE {}")
            out.write_text("structure\nQ1\n")
            res = CliRunner().invoke(
                cli_main,
                ["querywikidata", "-q", str(query), "-o", str(out)],
            )
            self.assertEqual(res.exit_code, 0, res.output)
            self.assertIn(f"No results for: {out}", res.output)
            self.assertFalse(out.exists())

    def test_searchclasses_all_sources_closest_only_spans_sources(self) -> None:
        """--closest-only keeps the closest class across sources, not one per source."""
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            args = ["searchclasses-all-sources", "--no-hierarchy", "--closest-only"]
            for source, pattern in (
                ("smarts", "[OX2H]"),
                ("smiles", "CCO"),
                ("cxsmiles", "*O"),
            ):
                path = tmp / f"{source}.tsv"
                path.write_text(f"class\tstructure\n{source}\t{pattern}\n")
                args += [f"--classes-{source}-file", str(path)]
            res = CliRunner().invoke(
                cli_main,
                [*args, "-s", "CCO", "--output-dir", str(tmp)],
            )
            self.assertEqual(res.exit_code, 0, res.output)
            df = polars.read_csv(
                tmp / "results_all_sources_by_class.tsv",
                separator="\t",
            )
        self.assertEqual(df["class_id"].to_list(), ["smiles"])

    def test_querywikidata_include_functional_groups(self) -> None:
        """querywikidata --include-functional-groups extends batch mode and fails in single-query mode."""
        from smartclass.cli import DEFAULT_FUNCTIONAL_GROUP_QUERY_BATCH

        runner = CliRunner()
        prev_cwd = Path.cwd()
        with (
            tempfile.TemporaryDirectory() as isolated_dir,
            patch("smartclass.resources.wikidata.query_wikidata") as mock_query,
        ):
            os.chdir(isolated_dir)
            try:
                res = runner.invoke(
                    cli_main,
                    ["querywikidata", "--include-functional-groups"],
                )
                self.assertEqual(res.exit_code, 0, res.output)
                expected_batch = (
                    DEFAULT_CLASS_QUERY_BATCH + DEFAULT_FUNCTIONAL_GROUP_QUERY_BATCH
                )
                self.assertEqual(mock_query.call_count, len(expected_batch))
                for call, (query_name, out_path) in zip(
                    mock_query.call_args_list,
                    expected_batch,
                    strict=True,
                ):
                    self.assertTrue(call.args[0].endswith(query_name))
                    self.assertEqual(call.args[1], str(out_path))
            finally:
                os.chdir(prev_cwd)

        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            rq = tmp / "q.rq"
            rq.write_text("SELECT * WHERE {}", encoding="utf-8")
            res_err = runner.invoke(
                cli_main,
                [
                    "querywikidata",
                    "-q",
                    str(rq),
                    "-o",
                    str(tmp / "out.tsv"),
                    "--include-functional-groups",
                ],
            )
            self.assertNotEqual(res_err.exit_code, 0)
            self.assertIn(
                "--include-functional-groups can only be used with the default batch",
                res_err.output,
            )

    def test_searchclasses_and_all_sources_output_suffix(self) -> None:
        """--output-suffix appends normalized suffix to exported TSV filenames."""
        runner = CliRunner()
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            classes_tsv = tmp / "classes.tsv"
            classes_tsv.write_text(
                "class\tstructure\nalcohol\t[CX4][OX2H]\n",
                encoding="utf-8",
            )
            out_dir = tmp / "out"
            res_sc = runner.invoke(
                cli_main,
                [
                    "searchclasses",
                    "-c",
                    str(classes_tsv),
                    "-s",
                    "CCO",
                    "--output-dir",
                    str(out_dir),
                    "--output-suffix",
                    "run1",
                ],
            )
            self.assertEqual(res_sc.exit_code, 0, res_sc.output)
            self.assertTrue((out_dir / "results_by_class_run1.tsv").is_file())
            self.assertTrue((out_dir / "results_by_structure_run1.tsv").is_file())

            res_all = runner.invoke(
                cli_main,
                [
                    "searchclasses-all-sources",
                    "--classes-smarts-file",
                    str(classes_tsv),
                    "--classes-smiles-file",
                    str(classes_tsv),
                    "--classes-cxsmiles-file",
                    str(classes_tsv),
                    "--no-hierarchy",
                    "-s",
                    "CCO",
                    "--output-dir",
                    str(out_dir),
                    "--output-suffix",
                    "-v2",
                ],
            )
            self.assertEqual(res_all.exit_code, 0, res_all.output)
            self.assertTrue(
                (out_dir / "results_all_sources_by_class-v2.tsv").is_file(),
            )
            self.assertTrue(
                (out_dir / "results_all_sources_by_structure-v2.tsv").is_file(),
            )

    def test_improveclasshierarchy_cli(self) -> None:
        """improveclasshierarchy infers P279 links and exports matches and QuickStatements."""
        runner = CliRunner()
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            classes_tsv = tmp / "classes.tsv"
            classes_tsv.write_text(
                "class\tstructure\n"
                "Q_METHYLPHENOL\tCc1ccccc1O\n"
                "Q_PHENOL\tc1ccccc1O\n"
                "Q_BENZENE\tc1ccccc1\n",
                encoding="utf-8",
            )
            tax_tsv = tmp / "taxonomy.tsv"
            tax_tsv.write_text(
                "class\tparent\nQ_PHENOL\tQ_BENZENE\n",
                encoding="utf-8",
            )
            out_dir = tmp / "hier_out"
            res = runner.invoke(
                cli_main,
                [
                    "improveclasshierarchy",
                    "-c",
                    str(classes_tsv),
                    "-t",
                    str(tax_tsv),
                    "--output-dir",
                    str(out_dir),
                    "--output-suffix",
                    "test",
                ],
            )
            self.assertEqual(res.exit_code, 0, res.output)
            self.assertIn("Found 1 links.", res.output)
            self.assertTrue((out_dir / "class_hierarchy_matches_test.tsv").is_file())
            self.assertTrue(
                (out_dir / "class_hierarchy_quickstatements_test.csv").is_file(),
            )

            res_no_export = runner.invoke(
                cli_main,
                [
                    "improveclasshierarchy",
                    "-c",
                    str(classes_tsv),
                    "--no-export",
                ],
            )
            self.assertEqual(res_no_export.exit_code, 0, res_no_export.output)
            self.assertIn("Found 2 links.", res_no_export.output)

            with patch(
                "smartclass.chem.classification.improve_class_hierarchy",
                return_value=[],
            ) as mock_improve:
                res_default = runner.invoke(
                    cli_main,
                    ["improveclasshierarchy", "--no-export"],
                )
                self.assertEqual(res_default.exit_code, 0, res_default.output)
                self.assertIn("Found 0 links.", res_default.output)
                self.assertIsNone(mock_improve.call_args.kwargs["classes_file"])


if __name__ == "__main__":
    unittest.main()
