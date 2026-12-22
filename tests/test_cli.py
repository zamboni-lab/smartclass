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

from smartclass.cli import DEFAULT_CLASS_QUERY_BATCH, main as cli_main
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


if __name__ == "__main__":
    unittest.main()
