"""Tests for external resource loaders (ChEBI, ChEMBL, ChemOnt, LOTUS, Wikidata)."""

from __future__ import annotations

import csv
import gzip
import pickle
import tempfile
import unittest
from contextlib import contextmanager
from pathlib import Path
from unittest.mock import patch

from rdkit import Chem
from rdkit.Chem import rdSubstructLibrary

from smartclass.resources.chebi.extract_chebi import extract_chebi
from smartclass.resources.chebi.get_chebi import get_chebi
from smartclass.resources.chembl.get_latest_chembl import get_latest_chembl
from smartclass.resources.chembl.latest_chembl_paths import latest_chembl_paths
from smartclass.resources.chembl.load_latest_chembl import load_latest_chembl
from smartclass.resources.chemont.get_chemont import get_chemont
from smartclass.resources.get_existing_classes import get_existing_classes
from smartclass.resources.get_existing_classified_datasets import (
    get_existing_classified_datasets,
)
from smartclass.resources.lotus.extract_smiles_lotus import main as lotus_main
from smartclass.resources.wikidata.query_wikidata import query_wikidata


class TestChebiAndChemontResources(unittest.TestCase):
    """Test ChEBI OBO extraction and ChEBI/ChemOnt download helpers."""

    def test_extract_chebi_stanza_edge_cases(self) -> None:
        """extract_chebi handles consecutive stanzas, empty terms, comment-only is_a, trailing Typedef."""
        obo = (
            "[Typedef]\n"
            "id: first_rel\n"
            "[Typedef]\n"
            "id: second_rel\n"
            "[Term]\n"
            "name: missing id term\n"
            "[Term]\n"
            "id: CHEBI:10\n"
            "is_a: ! empty comment only\n"
            "is_a: CHEBI:1 ! valid\n"
            "[Term]\n"
            "id: CHEBI:20\n"
            "is_a: CHEBI:10\n"
            "[Typedef]\n"
            "id: trailing_rel\n"
        )
        with tempfile.TemporaryDirectory() as tmpdir:
            src = Path(tmpdir) / "edge.obo"
            out = Path(tmpdir) / "edge.tsv"
            src.write_text(obo, encoding="utf-8")
            extract_chebi(str(src), str(out))
            with open(out, encoding="utf-8") as handle:
                rows = list(csv.DictReader(handle, delimiter="\t"))
            self.assertEqual(
                rows,
                [
                    {"id": "10", "inchikey": "", "parent": "1"},
                    {"id": "20", "inchikey": "", "parent": "10"},
                ],
            )

    def test_get_chebi_and_get_chemont_urls(self) -> None:
        """get_chebi and get_chemont invoke downloader with expected URLs and paths."""
        with patch(
            "smartclass.resources.chebi.get_chebi.download_file_if_not_exists",
        ) as mock_dl:
            get_chebi()
            self.assertEqual(mock_dl.call_count, 2)
            calls = [c.kwargs for c in mock_dl.call_args_list]
            self.assertTrue(calls[0]["url"].endswith("chebi.obo"))
            self.assertEqual(calls[0]["output"], "scratch/chebi.obo")
            self.assertTrue(calls[1]["url"].endswith("/chebi_lite_3_stars.sdf.gz"))
            self.assertEqual(
                calls[1]["output"],
                "scratch/ChEBI_lite_3star.sdf.gz",
            )

        with patch(
            "smartclass.resources.chemont.get_chemont.download_file_if_not_exists",
        ) as mock_dl:
            get_chemont()
            mock_dl.assert_called_once()
            self.assertTrue(
                mock_dl.call_args.kwargs["url"].endswith("ChemOnt_2_1.obo.zip"),
            )
            self.assertEqual(
                mock_dl.call_args.kwargs["output"],
                "scratch/ChemOnt_2_1.obo.zip",
            )


class TestChemblResources(unittest.TestCase):
    """Test ChEMBL path lookup, indexing, and cache loading."""

    def test_latest_chembl_paths_success_and_error(self) -> None:
        """latest_chembl_paths builds pickle paths and wraps lookup failures."""
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            with (
                patch(
                    "smartclass.resources.chembl.latest_chembl_paths.latest",
                    return_value="34",
                ),
                patch(
                    "smartclass.resources.chembl.latest_chembl_paths.join",
                    side_effect=lambda *parts, name: tmp / name,
                ),
            ):
                version, sssdata, ssslib = latest_chembl_paths()
                self.assertEqual(version, "34")
                self.assertEqual(sssdata, tmp / "sssdata.pkl")
                self.assertEqual(ssslib, tmp / "ssslib.pkl")

        with (
            patch(
                "smartclass.resources.chembl.latest_chembl_paths.latest",
                side_effect=ConnectionError("offline"),
            ),
            self.assertRaises(RuntimeError) as ctx,
        ):
            latest_chembl_paths()
        self.assertIn("Failed to retrieve ChEMBL paths", str(ctx.exception))

    def test_get_latest_chembl_tautomer_pattern_and_error(self) -> None:
        """get_latest_chembl filters mols and supports tautomer and pattern holders."""

        @contextmanager
        def fake_supplier(version: str):
            yield [
                Chem.MolFromSmiles("CCO"),
                None,
                Chem.MolFromSmiles("CCCCCCCC"),
            ]

        def failing_supplier(version: str):
            raise RuntimeError("corrupt sdf")

        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            data_path = tmp / "sssdata.pkl"
            lib_path = tmp / "ssslib.pkl"
            with (
                patch(
                    "smartclass.resources.chembl.get_latest_chembl.latest_chembl_paths",
                    return_value=("34", data_path, lib_path),
                ),
                patch(
                    "smartclass.resources.chembl.get_latest_chembl.chembl_downloader.supplier",
                    fake_supplier,
                ),
            ):
                get_latest_chembl(
                    fp_len=64,
                    max_atoms=5,
                    report_interval=2,
                    tautomer_fingerprints=True,
                )
                with open(data_path, "rb") as fh:
                    rows = pickle.load(fh)
                self.assertEqual(len(rows), 1)
                with open(lib_path, "rb") as fh:
                    lib = pickle.load(fh)
                self.assertEqual(len(lib), 1)
                query = Chem.MolFromSmarts("CO")
                assert query is not None
                self.assertEqual(list(lib.GetMatches(query)), [0])

                get_latest_chembl(
                    fp_len=64,
                    max_atoms=5,
                    report_interval=2,
                    tautomer_fingerprints=False,
                )
                with open(lib_path, "rb") as fh:
                    lib_pat = pickle.load(fh)
                self.assertEqual(len(lib_pat), 1)
                self.assertEqual(list(lib_pat.GetMatches(query)), [0])

            with (
                patch(
                    "smartclass.resources.chembl.get_latest_chembl.latest_chembl_paths",
                    return_value=("34", data_path, lib_path),
                ),
                patch(
                    "smartclass.resources.chembl.get_latest_chembl.chembl_downloader.supplier",
                    failing_supplier,
                ),
                self.assertRaises(RuntimeError) as ctx,
            ):
                get_latest_chembl()
            self.assertIn("corrupt sdf", str(ctx.exception))

    def test_load_latest_chembl_cache_rebuild_and_errors(self) -> None:
        """load_latest_chembl loads cached pickles, rebuilds missing/corrupt files, and surfaces errors."""
        ethanol = Chem.MolFromSmiles("CCO")
        assert ethanol is not None

        def write_valid_lib(target: Path) -> None:
            lib = rdSubstructLibrary.SubstructLibrary()
            lib.AddMol(ethanol)
            with open(target, "wb") as fh:
                pickle.dump(lib, fh)

        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            data_path = tmp / "sssdata.pkl"
            lib_path = tmp / "ssslib.pkl"
            write_valid_lib(lib_path)

            with (
                patch(
                    "smartclass.resources.chembl.load_latest_chembl.latest_chembl_paths",
                    return_value=("34", data_path, lib_path),
                ),
                patch(
                    "smartclass.resources.chembl.load_latest_chembl.get_latest_chembl",
                ) as mock_build,
            ):
                loaded = load_latest_chembl()
                self.assertEqual(len(loaded), 1)
                mock_build.assert_not_called()

            # Missing file triggers rebuild
            lib_path.unlink()
            with (
                patch(
                    "smartclass.resources.chembl.load_latest_chembl.latest_chembl_paths",
                    return_value=("34", data_path, lib_path),
                ),
                patch(
                    "smartclass.resources.chembl.load_latest_chembl.get_latest_chembl",
                    side_effect=lambda: write_valid_lib(lib_path),
                ) as mock_build,
            ):
                loaded = load_latest_chembl()
                self.assertEqual(len(loaded), 1)
                mock_build.assert_called_once()

            # Corrupted pickle is removed and rebuilt
            lib_path.write_bytes(b"corrupt")
            with (
                patch(
                    "smartclass.resources.chembl.load_latest_chembl.latest_chembl_paths",
                    return_value=("34", data_path, lib_path),
                ),
                patch(
                    "smartclass.resources.chembl.load_latest_chembl.get_latest_chembl",
                    side_effect=lambda: write_valid_lib(lib_path),
                ) as mock_build,
            ):
                loaded = load_latest_chembl()
                self.assertEqual(len(loaded), 1)
                mock_build.assert_called_once()

            # Rebuild failure propagates
            lib_path.unlink()
            with (
                patch(
                    "smartclass.resources.chembl.load_latest_chembl.latest_chembl_paths",
                    return_value=("34", data_path, lib_path),
                ),
                patch(
                    "smartclass.resources.chembl.load_latest_chembl.get_latest_chembl",
                    side_effect=RuntimeError("boom"),
                ),
                self.assertRaises(RuntimeError) as ctx,
            ):
                load_latest_chembl()
            self.assertIn("boom", str(ctx.exception))


class TestExistingDatasetsLotusAndWikidataQuery(unittest.TestCase):
    """Test existing dataset fetchers, LOTUS CLI main, and query_wikidata."""

    def test_get_existing_classes_and_datasets(self) -> None:
        """Dataset helpers load bundled JSON defaults and accept explicit dicts."""
        with patch(
            "smartclass.resources.get_existing_classes.load_json_from_url_or_path",
            return_value={"ok": True},
        ) as mock_load:
            get_existing_classes()
            names = {call.args[1] for call in mock_load.call_args_list}
            self.assertEqual(names, {"classyfire", "npclassifier"})

        with patch(
            "smartclass.resources.get_existing_classes.load_json_from_url_or_path",
            return_value={"custom": 1},
        ) as mock_load:
            get_existing_classes(
                {"a": "https://example.org/a.json", "blank": "", "bad": None},
            )
            mock_load.assert_called_once_with("https://example.org/a.json", "a")

        with patch(
            "smartclass.resources.get_existing_classified_datasets.download_file_if_not_exists",
        ) as mock_dl:
            get_existing_classified_datasets()
            self.assertEqual(mock_dl.call_count, 4)

        with patch(
            "smartclass.resources.get_existing_classified_datasets.download_file_if_not_exists",
        ) as mock_dl:
            get_existing_classified_datasets(
                {"a.csv": "https://example.org/a.csv", "skip": ""},
            )
            mock_dl.assert_called_once_with(
                "https://example.org/a.csv",
                "scratch/a.csv",
            )

    def test_lotus_main_cli_entry(self) -> None:
        """extract_smiles_lotus.main writes deduplicated gzipped SMILES."""
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            src = tmp / "lotus.csv"
            dst = tmp / "out.csv.gz"
            src.write_text("structure_smiles\nCCO\nCCO\nO\n", encoding="utf-8")
            lotus_main([str(src), str(dst)])
            with gzip.open(dst, "rt", encoding="utf-8") as fh:
                lines = [line.strip() for line in fh if line.strip()]
            self.assertEqual(lines[0], "smiles")
            self.assertEqual(set(lines[1:]), {"CCO", "O"})

    def test_query_wikidata_prefix_and_transform_filtering(self) -> None:
        """query_wikidata preserves URIs when requested and drops None transform rows."""
        sample_rows = [
            {"structure": "http://www.wikidata.org/entity/Q153", "smiles": "CCO"},
            {"structure": "http://www.wikidata.org/entity/Q999", "smiles": "INVALID@@"},
        ]
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            out_raw = tmp / "raw.tsv"
            out_tx = tmp / "tx.tsv"
            with (
                patch(
                    "smartclass.resources.wikidata.query_wikidata.read_query",
                    return_value="SELECT * WHERE {}",
                ),
                patch(
                    "smartclass.resources.wikidata.query_wikidata.get_request",
                    return_value=sample_rows,
                ),
            ):
                query_wikidata(
                    query="ignored.rq",
                    output=str(out_raw),
                    remove_prefix=False,
                    transform=None,
                )
                with open(out_raw, encoding="utf-8") as fh:
                    raw_rows = list(csv.DictReader(fh, delimiter="\t"))
                self.assertEqual(
                    raw_rows[0]["structure"],
                    "http://www.wikidata.org/entity/Q153",
                )

                query_wikidata(
                    query="ignored.rq",
                    output=str(out_tx),
                    remove_prefix=True,
                    transform="transform_smiles_to_formula",
                )
                with open(out_tx, encoding="utf-8") as fh:
                    tx_rows = list(csv.DictReader(fh, delimiter="\t"))
                self.assertEqual(
                    tx_rows,
                    [
                        {
                            "qid": "Q153",
                            "P274": '"C₂H₆O"',
                            "S887": "Q113907573",
                            "s233": '"CCO"',
                        },
                    ],
                )

    def test_bundled_new_sparql_queries_load(self) -> None:
        """All 6 newly added functional group and general formula queries load cleanly."""
        import importlib.resources

        from smartclass.helpers.read_query import read_query

        new_queries = [
            "queries/functional_groups_cxsmiles.rq",
            "queries/functional_groups_smarts.rq",
            "queries/functional_groups_smiles_canonical.rq",
            "queries/functional_groups_smiles_isomeric.rq",
            "queries/functional_groups_taxonomy.rq",
            "queries/classes_general_formula.rq",
        ]
        for rel_path in new_queries:
            ref = importlib.resources.files("smartclass.data") / rel_path
            with importlib.resources.as_file(ref) as path:
                text = read_query(str(path))
            self.assertIn("SELECT", text)
            if "functional_groups_" in rel_path:
                self.assertIn("Q170409", text)
                self.assertIn("Q141501897", text)
                self.assertIn("Q141501962", text)
            else:
                self.assertIn("P1673", text)


class TestResourcesMutationHardening(unittest.TestCase):
    """Kill mutation survivors across ChEBI, ChEMBL, and query_wikidata."""

    def test_extract_chebi_brackets_multi_bang_and_no_leak(self) -> None:
        """Non-stanza bracket lines, multi-'!' comments, and missing inchikey stay isolated."""
        obo = (
            "[Term]\n"
            "id: CHEBI:10 ! first ! second\n"
            'property_value: http://purl.obolibrary.org/obo/chebi/inchikey "KEY-1" xsd:string\n'
            "[not closed\n"
            "not opened]\n"
            "is_a: CHEBI:1 ! p1 ! p2\n"
            "[Term]\n"
            "id: CHEBI:20\n"
            "[Term]\n"
            "id: CHEBI:30\n"
            'property_value: chemrof:inchi_key_string "KEY-3" xsd:string\n'
        )
        with tempfile.TemporaryDirectory() as tmpdir:
            src = Path(tmpdir) / "multi.obo"
            out = Path(tmpdir) / "multi.tsv"
            src.write_text(obo, encoding="utf-8")
            extract_chebi(str(src), str(out))
            with open(out, encoding="utf-8") as fh:
                rows = list(csv.DictReader(fh, delimiter="\t"))
            self.assertEqual(
                rows,
                [
                    {"id": "10", "inchikey": "KEY-1", "parent": "1"},
                    {"id": "20", "inchikey": "", "parent": ""},
                    {"id": "30", "inchikey": "KEY-3", "parent": ""},
                ],
            )

    def test_chembl_exact_max_atoms_supplier_version_and_join_args(self) -> None:
        """Keep mols with atom count == max_atoms and forward exact version/path args."""
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            with (
                patch(
                    "smartclass.resources.chembl.latest_chembl_paths.latest",
                    return_value="34",
                ),
                patch(
                    "smartclass.resources.chembl.latest_chembl_paths.join",
                    side_effect=lambda *parts, name: tmp / name,
                ) as mock_join,
            ):
                latest_chembl_paths()
                self.assertEqual(
                    [c.args for c in mock_join.call_args_list],
                    [("chembl", "34"), ("chembl", "34")],
                )
                self.assertEqual(
                    [c.kwargs for c in mock_join.call_args_list],
                    [{"name": "sssdata.pkl"}, {"name": "ssslib.pkl"}],
                )

            seen_versions: list[str] = []

            @contextmanager
            def spy_supplier(version: str):
                seen_versions.append(version)
                # Oversized CCCCCC precedes valid CCCCC (atom count == max_atoms=5) to verify continue vs break
                yield [Chem.MolFromSmiles("CCCCCC"), Chem.MolFromSmiles("CCCCC")]

            data_path = tmp / "sssdata.pkl"
            lib_path = tmp / "ssslib.pkl"
            with (
                patch(
                    "smartclass.resources.chembl.get_latest_chembl.latest_chembl_paths",
                    return_value=("34", data_path, lib_path),
                ),
                patch(
                    "smartclass.resources.chembl.get_latest_chembl.chembl_downloader.supplier",
                    spy_supplier,
                ),
                self.assertLogs(
                    "smartclass.resources.chembl.get_latest_chembl",
                    level="DEBUG",
                ) as logs,
            ):
                # Default tautomer_fingerprints=True must attach a TautomerPatternHolder
                get_latest_chembl(fp_len=64, max_atoms=5, report_interval=2)
            self.assertEqual(seen_versions, ["34"])
            with open(data_path, "rb") as fh:
                self.assertEqual(len(pickle.load(fh)), 1)
            with open(lib_path, "rb") as fh:
                taut_lib = pickle.load(fh)
            self.assertIsNotNone(taut_lib.GetFpHolder())
            self.assertIsInstance(
                taut_lib.GetFpHolder(),
                rdSubstructLibrary.TautomerPatternHolder,
            )
            self.assertTrue(
                any("Processed 2 molecules" in line for line in logs.output),
            )

            with (
                patch(
                    "smartclass.resources.chembl.get_latest_chembl.latest_chembl_paths",
                    return_value=("34", data_path, lib_path),
                ),
                patch(
                    "smartclass.resources.chembl.get_latest_chembl.chembl_downloader.supplier",
                    spy_supplier,
                ),
            ):
                get_latest_chembl(
                    fp_len=64,
                    max_atoms=5,
                    report_interval=2,
                    tautomer_fingerprints=False,
                )
            with open(lib_path, "rb") as fh:
                plain_lib = pickle.load(fh)
            self.assertIsNotNone(plain_lib.GetFpHolder())
            self.assertIsInstance(
                plain_lib.GetFpHolder(),
                rdSubstructLibrary.PatternHolder,
            )
            self.assertNotIsInstance(
                plain_lib.GetFpHolder(),
                rdSubstructLibrary.TautomerPatternHolder,
            )

    def test_query_wikidata_forwards_url_query_and_lists_transforms(self) -> None:
        """query_wikidata forwards resolved URL/query and formats unknown transform errors."""
        with tempfile.TemporaryDirectory() as tmpdir:
            out = Path(tmpdir) / "out.tsv"
            with (
                patch(
                    "smartclass.resources.wikidata.query_wikidata.read_query",
                    return_value="SELECT ?s WHERE {}",
                ) as mock_rq,
                patch(
                    "smartclass.resources.wikidata.query_wikidata.get_request",
                    return_value=[{"s": "http://www.wikidata.org/entity/Q1"}],
                ) as mock_get,
            ):
                query_wikidata(
                    query="custom.rq",
                    output=str(out),
                    url="https://custom.example/sparql",
                )
                mock_rq.assert_called_once_with("custom.rq")
                mock_get.assert_called_once_with(
                    url="https://custom.example/sparql",
                    query="SELECT ?s WHERE {}",
                )
            self.assertEqual(out.read_text(encoding="utf-8").splitlines(), ["s", "Q1"])

            with (
                patch(
                    "smartclass.resources.wikidata.query_wikidata.read_query",
                    return_value="SELECT ?s WHERE {}",
                ),
                patch(
                    "smartclass.resources.wikidata.query_wikidata.get_request",
                    return_value=[],
                ),
                self.assertRaises(ValueError) as ctx,
            ):
                query_wikidata(
                    query="custom.rq",
                    output=str(out),
                    transform="nope",
                )
            self.assertIn("transform_smiles_to_mass, ", str(ctx.exception))


if __name__ == "__main__":
    unittest.main()
