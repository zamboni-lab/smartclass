"""Tests for smartclass I/O utilities and bundled package data loaders."""

from __future__ import annotations

import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import polars
from requests.exceptions import RequestException

from smartclass.config import Config
from smartclass.exceptions import DataExportError, DataLoadingError, InvalidInputError
from smartclass.io import (
    export_dict_to_json,
    export_results,
    load_csv_from_path,
    load_external_classes_file,
    load_json_from_path,
    load_json_from_url,
    load_json_from_url_or_path,
    load_pkg_bitter_smiles,
    load_pkg_chemical_hierarchy,
    load_pkg_classes,
    load_pkg_data,
    load_pkg_file,
    load_pkg_mappings,
    load_pkg_mia,
    load_smiles,
    load_tsv_from_path,
)


class TestJsonAndResultsIO(unittest.TestCase):
    """Test JSON and CSV/TSV export and loading helpers."""

    def test_export_dict_to_json_unicode_and_errors(self) -> None:
        """export_dict_to_json writes UTF-8 JSON to nested dirs and raises DataExportError."""
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            out = tmp / "nested" / "data.json"
            payload = {"formula": "C₂H₆O", "count": 1}
            export_dict_to_json(payload, str(out))
            self.assertEqual(json.loads(out.read_text(encoding="utf-8")), payload)

            with self.assertRaises(DataExportError) as ctx_type:
                export_dict_to_json({"bad": {1, 2}}, str(tmp / "bad.json"))
            self.assertIn("bad.json", str(ctx_type.exception))

            with self.assertRaises(DataExportError) as ctx_dir:
                export_dict_to_json({"ok": 1}, str(tmp))
            self.assertIn(str(tmp), str(ctx_dir.exception))

    def test_export_results_empty_and_os_error(self) -> None:
        """export_results skips empty input and wraps OSError in DataExportError."""
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            empty_out = tmp / "empty.tsv"
            export_results(empty_out, [])
            self.assertFalse(empty_out.exists())

            with self.assertRaises(DataExportError):
                export_results(tmp, [{"a": 1}])

    def test_load_csv_tsv_and_external_classes_errors(self) -> None:
        """CSV, TSV, and external class loaders validate paths and columns."""
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            csv_file = tmp / "sample.csv"
            csv_file.write_text("a,b\n1,x\n2,y\n", encoding="utf-8")
            df = load_csv_from_path(str(csv_file))
            self.assertEqual(df["a"].to_list(), [1, 2])
            self.assertEqual(df["b"].to_list(), ["x", "y"])

            with self.assertRaises(DataLoadingError):
                load_csv_from_path(str(tmp / "missing.csv"))

            with self.assertRaises(DataLoadingError):
                load_tsv_from_path(str(tmp / "missing.tsv"))

            with self.assertRaises(DataLoadingError):
                load_external_classes_file(str(tmp / "missing.tsv"))

            bad_cls = tmp / "bad_classes.tsv"
            bad_cls.write_text("wrong\tcols\n1\t2\n", encoding="utf-8")
            with self.assertRaises(DataLoadingError):
                load_external_classes_file(str(bad_cls), "class_id", "class_smarts")

    def test_load_json_helpers_and_cache(self) -> None:
        """JSON loaders handle local paths, fetch failures, cache hits, and path traversal."""
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            src = tmp / "local.json"
            src.write_text('{"k": "v"}', encoding="utf-8")
            self.assertEqual(load_json_from_path(str(src)), {"k": "v"})

            cfg = Config(cache_dir=tmp / "cache")
            with (
                patch("smartclass.io.load_json_from_url.get_config", return_value=cfg),
                patch(
                    "smartclass.io.load_json_from_url.pooch.retrieve",
                    side_effect=RequestException("timeout"),
                ),
            ):
                self.assertIsNone(load_json_from_url("https://example.org/x.json"))

            bad_json = tmp / "bad.json"
            bad_json.write_text("{not json", encoding="utf-8")
            with (
                patch("smartclass.io.load_json_from_url.get_config", return_value=cfg),
                patch(
                    "smartclass.io.load_json_from_url.pooch.retrieve",
                    return_value=str(bad_json),
                ),
            ):
                self.assertIsNone(load_json_from_url("https://example.org/bad.json"))

            for invalid_name in ("", "../escape", "sub/dir", ".."):
                with self.assertRaises(InvalidInputError):
                    load_json_from_url_or_path(
                        "https://example.org/a.json",
                        invalid_name,
                        cache_dir=tmp / "jcache",
                    )

            cache_dir = tmp / "jcache"
            with patch(
                "smartclass.io.load_json_from_url_or_path.load_json_from_url",
                return_value={"cached": 42},
            ) as mock_fetch:
                first = load_json_from_url_or_path(
                    "https://example.org/a.json",
                    "alpha",
                    cache_dir=cache_dir,
                )
                second = load_json_from_url_or_path(
                    "https://example.org/a.json",
                    "alpha",
                    cache_dir=cache_dir,
                )
                self.assertEqual(first, {"cached": 42})
                self.assertEqual(second, {"cached": 42})
                mock_fetch.assert_called_once_with(url="https://example.org/a.json")
                self.assertTrue((cache_dir / "alpha.json").is_file())

            with patch(
                "smartclass.io.load_json_from_url_or_path.load_json_from_url",
                return_value=None,
            ):
                missing = load_json_from_url_or_path(
                    "https://example.org/none.json",
                    "missing",
                    cache_dir=cache_dir,
                )
                self.assertIsNone(missing)
                self.assertFalse((cache_dir / "missing.json").exists())


class TestPackageDataAndHierarchyLoaders(unittest.TestCase):
    """Test bundled package data loaders, hierarchy parser, and load_smiles edges."""

    def test_load_pkg_file_formats_and_errors(self) -> None:
        """load_pkg_file handles .tsv, .json, .csv, unsupported format, and bad package."""
        tsv_df = load_pkg_file("classes_smarts.tsv")
        self.assertIsInstance(tsv_df, polars.DataFrame)
        self.assertGreater(len(tsv_df), 0)

        json_df = load_pkg_file("existing_classes.json")
        self.assertIsInstance(json_df, polars.DataFrame)
        self.assertIn("classyfire", json_df.columns)

        with tempfile.TemporaryDirectory() as tmpdir:
            sample_csv = Path(tmpdir) / "sample.csv"
            sample_csv.write_text("x,y\n1,a\n", encoding="utf-8")
            with patch(
                "smartclass.io.load_pkg_file.importlib.resources.files",
                return_value=Path(tmpdir),
            ):
                csv_df = load_pkg_file("sample.csv")
                self.assertEqual(csv_df["x"].to_list(), [1])

        with self.assertRaises(DataLoadingError) as ctx_fmt:
            load_pkg_file("queries/classes_smarts.rq")
        self.assertIn("Unsupported file format", str(ctx_fmt.exception))

        with self.assertRaises(DataLoadingError):
            load_pkg_file("missing.tsv", directory="nonexistent.pkg")

    def test_load_pkg_wrappers(self) -> None:
        """All bundled package data wrapper functions return non-empty DataFrames."""
        bitter = load_pkg_bitter_smiles()
        self.assertGreater(len(bitter), 0)
        self.assertIn("smiles", bitter.columns)

        classes = load_pkg_classes()
        self.assertGreater(len(classes), 0)
        self.assertIn("class_id", classes.columns)

        mappings = load_pkg_mappings()
        self.assertGreater(len(mappings), 0)

        mia = load_pkg_mia()
        self.assertEqual(len(mia), 99)

        c, m, mi = load_pkg_data()
        self.assertEqual(len(c), len(classes))
        self.assertEqual(len(m), len(mappings))
        self.assertEqual(len(mi), len(mia))

    def test_load_pkg_chemical_hierarchy_edges(self) -> None:
        """Hierarchy loader handles missing files, legacy cols, ragged rows, and errors."""
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            with self.assertRaises(DataLoadingError):
                load_pkg_chemical_hierarchy(tmp / "missing.tsv")

            legacy = tmp / "legacy.tsv"
            legacy.write_text("idx\tc\tp\n0\tQ2\tQ1\n", encoding="utf-8")
            self.assertEqual(
                load_pkg_chemical_hierarchy(legacy),
                {"Q2": [], "Q1": ["Q2"]},
            )

            too_narrow = tmp / "narrow.tsv"
            too_narrow.write_text("a\tb\n1\t2\n", encoding="utf-8")
            with self.assertRaises(DataLoadingError):
                load_pkg_chemical_hierarchy(too_narrow)

            mixed = tmp / "mixed.tsv"
            mixed.write_text(
                "class\tparent\tlabel\n"
                "short_row\n"
                "root_only\t\tRoot\n"
                "\torphan_parent\tOrphan\n"
                "child\troot_only\tChild\n",
                encoding="utf-8",
            )
            hier = load_pkg_chemical_hierarchy(mixed)
            self.assertEqual(
                hier,
                {
                    "root_only": ["child"],
                    "orphan_parent": [],
                    "child": [],
                },
            )

            with self.assertRaises(DataLoadingError):
                load_pkg_chemical_hierarchy(tmp)

    def test_load_smiles_edges(self) -> None:
        """load_smiles handles limit=None, missing files, missing cols, and empty files."""
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            valid = tmp / "mols.tsv"
            valid.write_text("smiles\nCCO\nO\nCCO\n", encoding="utf-8")
            self.assertEqual(load_smiles(valid), ["CCO", "O"])

            with self.assertRaises(DataLoadingError) as ctx_nf:
                load_smiles(tmp / "missing.tsv")
            self.assertIn("File not found", str(ctx_nf.exception))

            with self.assertRaises(DataLoadingError) as ctx_col:
                load_smiles(valid, column="nope")
            self.assertIn("nope", str(ctx_col.exception))

            empty = tmp / "empty.tsv"
            empty.write_text("", encoding="utf-8")
            with self.assertRaises(DataLoadingError):
                load_smiles(empty)


class TestIOMutationHardening(unittest.TestCase):
    """Kill mutation survivors in smartclass.io modules."""

    def test_export_formats_and_error_attributes(self) -> None:
        """Check JSON indent/unicode, CSV delimiter, nested idempotent mkdir, and error attrs."""
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            json_out = tmp / "a" / "b" / "data.json"
            export_dict_to_json({"formula": "C₂H₆O"}, str(json_out))
            export_dict_to_json({"formula": "C₂H₆O"}, str(json_out))
            raw_json = json_out.read_text(encoding="utf-8")
            self.assertIn('\n    "formula": "C₂H₆O"', raw_json)

            with self.assertRaises(DataExportError) as ctx_je:
                export_dict_to_json({"bad": {1}}, str(tmp / "x.json"))
            self.assertTrue(ctx_je.exception.reason)

            csv_out = tmp / "c" / "d" / "out.csv"
            export_results(csv_out, [{"a": 1, "b": 2}])
            export_results(csv_out, [{"a": 1, "b": 2}])
            self.assertEqual(csv_out.read_text(encoding="utf-8").splitlines()[0], "a,b")

            with self.assertRaises(DataExportError) as ctx_re:
                export_results(tmp, [{"a": 1}])
            self.assertEqual(ctx_re.exception.destination, str(tmp))
            self.assertTrue(ctx_re.exception.reason)

    def test_loaders_kwargs_separators_and_error_attributes(self) -> None:
        """Check pooch kwargs, cache_dir default, '.' name, .csv/.CSV separators, and ragged lines."""
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            cfg = Config(cache_dir=tmp / "cache")
            sample = tmp / "ok.json"
            sample.write_text('{"ok": 1}', encoding="utf-8")
            with (
                patch("smartclass.io.load_json_from_url.get_config", return_value=cfg),
                patch(
                    "smartclass.io.load_json_from_url.pooch.retrieve",
                    return_value=str(sample),
                ) as mock_ret,
                patch(
                    "smartclass.io.load_json_from_url.pooch.HTTPDownloader",
                ) as mock_dl_cls,
            ):
                self.assertEqual(
                    load_json_from_url("https://example.org/ok.json"),
                    {"ok": 1},
                )
                mock_dl_cls.assert_called_once_with(
                    timeout=cfg.http_timeout,
                    headers={"User-Agent": cfg.user_agent},
                )
                self.assertEqual(
                    mock_ret.call_args.kwargs["url"],
                    "https://example.org/ok.json",
                )
                self.assertIsNone(mock_ret.call_args.kwargs["known_hash"])
                self.assertEqual(
                    mock_ret.call_args.kwargs["path"],
                    str(cfg.cache_dir / "json_cache"),
                )

            with self.assertRaises(InvalidInputError) as ctx_dot:
                load_json_from_url_or_path("https://example.org/x.json", ".")
            self.assertEqual(ctx_dot.exception.parameter, "name")
            self.assertEqual(ctx_dot.exception.value, ".")
            self.assertTrue(ctx_dot.exception.reason)

            # cache_dir=None falls back to get_config().cache_dir
            with (
                patch(
                    "smartclass.io.load_json_from_url_or_path.get_config",
                    return_value=cfg,
                ),
                patch(
                    "smartclass.io.load_json_from_url_or_path.load_json_from_url",
                    return_value={"v": 2},
                ),
            ):
                self.assertEqual(
                    load_json_from_url_or_path("https://example.org/v.json", "vcache"),
                    {"v": 2},
                )
            self.assertTrue((cfg.cache_dir / "vcache.json").is_file())

            # load_external_classes_file: .CSV uppercase, defaults, ragged line
            cls_csv = tmp / "EXT.CSV"
            cls_csv.write_text(
                "class,structure\nalc,[OX2H],extra_col\n",
                encoding="utf-8",
            )
            ext_df = load_external_classes_file(cls_csv)
            self.assertEqual(ext_df.columns, ["class_id", "class_smarts"])
            self.assertEqual(ext_df["class_id"].to_list(), ["alc"])

            with self.assertRaises(DataLoadingError) as ctx_ext:
                load_external_classes_file(tmp / "nope.tsv")
            self.assertEqual(ctx_ext.exception.source, str(tmp / "nope.tsv"))
            self.assertTrue(ctx_ext.exception.reason)

            # load_csv_from_path / load_tsv_from_path error attributes
            with self.assertRaises(DataLoadingError) as ctx_csv:
                load_csv_from_path(str(tmp / "nope.csv"))
            self.assertEqual(ctx_csv.exception.source, str(tmp / "nope.csv"))
            self.assertTrue(ctx_csv.exception.reason)

            with self.assertRaises(DataLoadingError) as ctx_tsv:
                load_tsv_from_path(str(tmp / "nope.tsv"))
            self.assertEqual(ctx_tsv.exception.source, str(tmp / "nope.tsv"))
            self.assertTrue(ctx_tsv.exception.reason)

            # load_pkg_file extensionless filename error message contains 'none'
            with self.assertRaises(DataLoadingError) as ctx_pkg:
                load_pkg_file("NOEXT")
            self.assertEqual(ctx_pkg.exception.source, "NOEXT")
            self.assertIn("none", str(ctx_pkg.exception))

            # load_pkg_chemical_hierarchy: only 'class' without 'parent' (< 3 cols) fails
            only_cls = tmp / "only_cls.tsv"
            only_cls.write_text("class\tlabel\nQ1\tfoo\n", encoding="utf-8")
            with self.assertRaises(DataLoadingError) as ctx_hier:
                load_pkg_chemical_hierarchy(only_cls)
            self.assertEqual(ctx_hier.exception.source, str(only_cls))
            self.assertTrue(ctx_hier.exception.reason)

            # load_smiles: .csv and .TSV uppercase + error attrs
            csv_smi = tmp / "mols.csv"
            csv_smi.write_text("smiles\nCCO\nO\n", encoding="utf-8")
            self.assertEqual(load_smiles(csv_smi), ["CCO", "O"])
            tsv_smi = tmp / "MOLS.TSV"
            tsv_smi.write_text("smiles\tid\nCCO\t1\n", encoding="utf-8")
            self.assertEqual(load_smiles(tsv_smi), ["CCO"])
            self.assertEqual(load_smiles(tsv_smi, limit=0), [])

            with self.assertRaises(DataLoadingError) as ctx_sl:
                load_smiles(tmp / "nope.tsv")
            self.assertEqual(ctx_sl.exception.source, str(tmp / "nope.tsv"))
            self.assertTrue(ctx_sl.exception.reason)


if __name__ == "__main__":
    unittest.main()
