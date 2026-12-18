"""Boundary validation and error-propagation tests across refactored modules."""

from __future__ import annotations

import os
import tempfile
import unittest
from pathlib import Path
from unittest.mock import MagicMock, patch

from click.testing import CliRunner
from requests.exceptions import ConnectionError as RequestsConnectionError
from requests.exceptions import HTTPError, RequestException

from smartclass.chem.classification.search_classes import search_classes
from smartclass.chem.conversion.convert_smiles_to_mol import convert_smiles_to_mol
from smartclass.chem.helpers.check_missing_stereochemistry import (
    check_missing_stereochemistry,
)
from smartclass.chem.similarity.calculate_structural_similarity import (
    calculate_structural_similarity,
)
from smartclass.cli import main as cli_main
from smartclass.config import Config, reset_config
from smartclass.exceptions import NetworkError
from smartclass.helpers.download_file_if_not_exists import download_file_if_not_exists
from smartclass.helpers.get_request import get_request
from smartclass.resources.lotus.extract_smiles_lotus import extract_lotus_smiles
from smartclass.resources.wikidata.query_wikidata import query_wikidata


class TestBoundaryContracts(unittest.TestCase):
    """Test refactored boundary contracts and error handling."""

    def setUp(self) -> None:
        reset_config()

    def tearDown(self) -> None:
        reset_config()

    def test_extract_lotus_smiles_is_pure_on_import_and_deduplicates(self) -> None:
        """Importing LOTUS helper does no I/O; function deduplicates SMILES cleanly."""
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            src = tmp / "lotus.csv"
            dst = tmp / "nested" / "lotus_smiles.csv.gz"
            src.write_text(
                "structure_smiles,other\nCCO,1\nCCO,2\nCC(=O)O,3\n",
                encoding="utf-8",
            )

            out = extract_lotus_smiles(src, dst)

            self.assertEqual(out, dst)
            self.assertTrue(dst.exists())
            import gzip

            with gzip.open(dst, "rt", encoding="utf-8") as handle:
                lines = [line.strip() for line in handle if line.strip()]
            self.assertEqual(lines[0], "smiles")
            self.assertEqual(set(lines[1:]), {"CCO", "CC(=O)O"})

    def test_download_file_skips_existing_retrieves_and_raises_network_error(self) -> None:
        """Downloader skips existing targets, uses pooch.retrieve, and surfaces NetworkError."""
        with tempfile.TemporaryDirectory() as tmpdir:
            existing = Path(tmpdir) / "already.tsv"
            existing.write_text("ok\n", encoding="utf-8")
            with patch(
                "smartclass.helpers.download_file_if_not_exists.pooch.retrieve",
            ) as mock_retrieve:
                download_file_if_not_exists("https://example.org/data.tsv", str(existing))
                mock_retrieve.assert_not_called()

            target = Path(tmpdir) / "sub" / "downloaded.tsv"
            with patch(
                "smartclass.helpers.download_file_if_not_exists.pooch.retrieve",
                return_value=str(target),
            ) as mock_retrieve:
                download_file_if_not_exists("https://example.org/data.tsv", str(target))
                mock_retrieve.assert_called_once()
                self.assertTrue(target.parent.exists())

            failing = Path(tmpdir) / "sub2" / "fail.tsv"
            with (
                patch(
                    "smartclass.helpers.download_file_if_not_exists.pooch.retrieve",
                    side_effect=RequestException("connection reset"),
                ),
                self.assertRaises(NetworkError),
            ):
                download_file_if_not_exists("https://example.org/fail.tsv", str(failing))

    def test_query_wikidata_rejects_unknown_transform(self) -> None:
        """Unknown transform raises ValueError instead of being silently ignored."""
        with (
            tempfile.TemporaryDirectory() as tmpdir,
            patch(
                "smartclass.resources.wikidata.query_wikidata.read_query",
                return_value="SELECT * WHERE {}",
            ),
            patch(
                "smartclass.resources.wikidata.query_wikidata.get_request",
                return_value=[{"item": "http://www.wikidata.org/entity/Q1"}],
            ),
            self.assertRaises(ValueError),
        ):
            query_wikidata(
                query="ignored.rq",
                output=str(Path(tmpdir) / "out.tsv"),
                transform="nonexistent_transform",
            )

    def test_search_classes_does_not_fallback_to_chembl_on_invalid_user_smiles(self) -> None:
        """Explicit empty or unparseable SMILES must not trigger ChEMBL fallback."""
        with patch(
            "smartclass.chem.classification.search_classes.load_latest_chembl",
        ) as mock_chembl:
            results = search_classes(smiles=["INVALID_SMILES_@@@"], export=False)
            self.assertEqual(results, [])
            mock_chembl.assert_not_called()

    def test_calculate_structural_similarity_fresh_default_options(self) -> None:
        """MCES helper constructs fresh options when none are passed."""
        mol1 = convert_smiles_to_mol("CCO")
        mol2 = convert_smiles_to_mol("CCCO")
        assert mol1 is not None and mol2 is not None
        res = calculate_structural_similarity(mol1, mol2)
        self.assertIsInstance(res, list)

    def test_check_missing_stereochemistry_defined_and_undefined(self) -> None:
        """Configured stereocenters return False; unspecified return bool; invalid returns None."""
        self.assertFalse(check_missing_stereochemistry("N[C@@H](C)C(=O)O"))
        self.assertTrue(check_missing_stereochemistry("NC(C)C(=O)O"))
        self.assertIsNone(check_missing_stereochemistry("INVALID_SMILES_@@@"))

    def test_get_request_resets_response_between_retries(self) -> None:
        """Attempt-1 HTTP status must not leak into an attempt-2 connection error."""
        resp_503 = MagicMock()
        resp_503.status_code = 503
        resp_503.raise_for_status.side_effect = HTTPError(response=resp_503)

        config = Config(
            wikidata_endpoint="https://example.org/sparql",
            qlever_endpoint="https://qlever.example.org/sparql",
            http_max_retries=2,
            http_base_delay=0.0,
        )
        with (
            patch(
                "smartclass.helpers.get_request.get_config",
                return_value=config,
            ),
            patch("smartclass.helpers.get_request.time.sleep"),
            patch(
                "smartclass.helpers.get_request.requests.get",
                side_effect=[
                    resp_503,
                    RequestsConnectionError("network dropped"),
                    RequestsConnectionError("qlever down"),
                ],
            ),
            self.assertRaises(NetworkError) as ctx,
        ):
            get_request(url="https://example.org/sparql", query="SELECT * WHERE {}")

        self.assertIsNone(ctx.exception.status_code)

    def test_config_warns_on_invalid_int_env_and_defers_dirs(self) -> None:
        """Invalid numeric env overrides warn rather than failing silently."""
        with tempfile.TemporaryDirectory() as tmpdir:
            out_dir = Path(tmpdir) / "out"
            cache_dir = Path(tmpdir) / "cache"
            with (
                patch.dict(os.environ, {"SMARTCLASS_HTTP_TIMEOUT": "not_an_int"}),
                self.assertLogs("smartclass.config", level="WARNING"),
            ):
                cfg = Config(output_dir=out_dir, cache_dir=cache_dir)

            self.assertEqual(cfg.http_timeout, 60)
            self.assertFalse(out_dir.exists())
            self.assertFalse(cache_dir.exists())
            cfg.get_output_path("a.tsv")
            self.assertTrue(out_dir.exists())

    def test_cli_help_and_invalid_transform_rejected(self) -> None:
        """CLI help succeeds and unknown transforms fail loudly."""
        runner = CliRunner()
        res_help = runner.invoke(cli_main, ["querywikidata", "--help"])
        self.assertEqual(res_help.exit_code, 0, res_help.output)
        self.assertIn("transform_smiles_i_to_smiles_i", res_help.output)

        res_bad = runner.invoke(
            cli_main,
            ["querywikidata", "-t", "not_a_real_transform"],
        )
        self.assertNotEqual(res_bad.exit_code, 0)
