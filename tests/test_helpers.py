"""Tests for helper functions."""

from __future__ import annotations

import tempfile
import unittest
from pathlib import Path


class TestSampleList(unittest.TestCase):
    """Test sample_list function."""

    def test_sample_smaller_than_list(self):
        """Test sampling fewer items than list length."""
        from smartclass.helpers.sample_list import sample_list

        items = list(range(100))
        result = sample_list(items, max_samples=10)

        self.assertEqual(len(result), 10)
        # All items should be from original list
        for item in result:
            self.assertIn(item, items)

    def test_sample_larger_than_list(self):
        """Test sampling more items than list length."""
        from smartclass.helpers.sample_list import sample_list

        items = list(range(5))
        result = sample_list(items, max_samples=100)

        self.assertEqual(len(result), 5)

    def test_sample_empty_list(self):
        """Test sampling from empty list."""
        from smartclass.helpers.sample_list import sample_list

        result = sample_list([], max_samples=10)

        self.assertEqual(len(result), 0)

    def test_randomness(self):
        """Test that sampling is deterministic when seeded and varies across calls."""
        import random

        from smartclass.helpers.sample_list import sample_list

        items = list(range(100))
        state = random.getstate()
        try:
            random.seed(42)
            results = [tuple(sample_list(items, max_samples=10)) for _ in range(5)]
        finally:
            random.setstate(state)

        unique_results = set(results)
        self.assertGreater(len(unique_results), 1)


class TestConvertListOfDict(unittest.TestCase):
    """Test convert_list_of_dict function."""

    def test_basic_conversion(self):
        """Test basic list to dict conversion."""
        from smartclass.helpers.convert_list_of_dict import convert_list_of_dict

        data = [
            {"name": "Alice", "group": "A"},
            {"name": "Bob", "group": "A"},
            {"name": "Charlie", "group": "B"},
        ]

        result = convert_list_of_dict(data, key="name", value="group")

        self.assertEqual(result["Alice"], ["A"])
        self.assertEqual(result["Bob"], ["A"])
        self.assertEqual(result["Charlie"], ["B"])

    def test_inverted_conversion(self):
        """Test inverted conversion (group by value)."""
        from smartclass.helpers.convert_list_of_dict import convert_list_of_dict

        data = [
            {"name": "Alice", "group": "A"},
            {"name": "Bob", "group": "A"},
            {"name": "Charlie", "group": "B"},
        ]

        result = convert_list_of_dict(data, key="name", value="group", invert=True)

        self.assertEqual(set(result["A"]), {"Alice", "Bob"})
        self.assertEqual(result["B"], ["Charlie"])

    def test_empty_list(self):
        """Test with empty list."""
        from smartclass.helpers.convert_list_of_dict import convert_list_of_dict

        result = convert_list_of_dict([], key="a", value="b")

        self.assertEqual(result, {})


class TestSplitCsv(unittest.TestCase):
    """Test split_csv function."""

    def test_splits_into_chunks_with_header(self):
        """Each output chunk keeps the header and respects lines_per_file."""
        from smartclass.helpers.split_csv import split_csv

        with tempfile.TemporaryDirectory() as tmp:
            input_file = Path(tmp) / "input.csv"
            input_file.write_text("a,b\n1,2\n3,4\n5,6\n", encoding="utf-8")

            output_dir = Path(tmp) / "out"
            split_csv(str(input_file), str(output_dir), lines_per_file=2)

            chunks = sorted(output_dir.glob("split_*.csv"))
            self.assertEqual(len(chunks), 2)
            for chunk in chunks:
                first_line = chunk.read_text(encoding="utf-8").splitlines()[0]
                self.assertEqual(first_line, "a,b")

    def test_rejects_non_positive_lines_per_file(self):
        """lines_per_file must be positive."""
        from smartclass.helpers.split_csv import split_csv

        with tempfile.TemporaryDirectory() as tmp:
            input_file = Path(tmp) / "input.csv"
            input_file.write_text("a\n1\n", encoding="utf-8")

            with self.assertRaises(ValueError):
                split_csv(str(input_file), str(Path(tmp) / "out"), lines_per_file=0)


class TestCombineCsvFiles(unittest.TestCase):
    """Test combine_csv_files function."""

    def test_combines_files(self):
        """Rows from all input files are concatenated."""
        import polars

        from smartclass.helpers.combine_csv_files import combine_csv_files

        with tempfile.TemporaryDirectory() as tmp:
            file_a = Path(tmp) / "a.tsv"
            file_b = Path(tmp) / "b.tsv"
            file_a.write_text("x\n1\n", encoding="utf-8")
            file_b.write_text("x\n2\n", encoding="utf-8")
            output = Path(tmp) / "combined.tsv"

            combine_csv_files([str(file_a), str(file_b)], str(output))

            df = polars.read_csv(output, separator="\t")
            self.assertEqual(df["x"].to_list(), [1, 2])

    def test_rejects_empty_input(self):
        """An empty input list is rejected with a clear error."""
        from smartclass.helpers.combine_csv_files import combine_csv_files

        with self.assertRaises(ValueError):
            combine_csv_files([], "out.tsv")


class TestConvertChemicalFormula(unittest.TestCase):
    """Test convert_chemical_formula function."""

    def test_basic_formula(self):
        """Test basic formula conversion."""
        from smartclass.helpers.convert_chemical_formula import convert_chemical_formula

        result = convert_chemical_formula("H2O")

        self.assertIn("₂", result)

    def test_complex_formula(self):
        """Test complex formula with charges."""
        from smartclass.helpers.convert_chemical_formula import convert_chemical_formula

        result = convert_chemical_formula("C6H12O6")

        self.assertIn("₆", result)
        self.assertIn("₁₂", result)

    def test_charged_and_leading_digit_formulas(self):
        """Test ion charges and leading digits convert cleanly."""
        from smartclass.helpers.convert_chemical_formula import convert_chemical_formula

        self.assertEqual(convert_chemical_formula("Fe+2"), "Fe²⁺")
        self.assertEqual(convert_chemical_formula("C2O4-2"), "C₂O₄²⁻")
        self.assertEqual(convert_chemical_formula("2H2O"), "₂H₂O")


class TestGetNumAtomsBonds(unittest.TestCase):
    """Test get_num_atoms_bonds function."""

    def test_ethanol(self):
        """Test atom+bond count for ethanol."""
        from smartclass.chem.conversion.convert_smiles_to_mol import (
            convert_smiles_to_mol,
        )
        from smartclass.chem.helpers.get_num_atoms_bonds import get_num_atoms_bonds

        mol = convert_smiles_to_mol("CCO")
        assert mol is not None
        count = get_num_atoms_bonds(mol)

        # Ethanol: 3 heavy atoms + 2 bonds = 5 (without hydrogens)
        self.assertIsInstance(count, int)
        self.assertEqual(count, 5)


class TestSmilesInchiAndTautomerHelpers(unittest.TestCase):
    """Test SMILES, InChI layer, stereochemistry, and tautomerization helpers."""

    def test_check_smiles_isomeric(self):
        """Test isomeric marker detection including backslash and canonicalization."""
        from smartclass.helpers.check_smiles_isomeric import check_smiles_isomeric

        self.assertIsNone(check_smiles_isomeric(r"C\C=C\C"))
        self.assertIsNone(check_smiles_isomeric("N[C@@H](C)C(=O)O"))
        self.assertIsNone(check_smiles_isomeric("[13C]C"))
        self.assertEqual(check_smiles_isomeric("CCO"), "CCO")
        self.assertIsNone(check_smiles_isomeric("https://example.org/CCO"))
        self.assertEqual(
            check_smiles_isomeric("N[C@@H](C)C(=O)O", transform_to_canonical=True),
            "CC(N)C(=O)O",
        )
        self.assertIsNone(check_smiles_isomeric(None))

    def test_check_smiles_contains_no_isotope(self):
        """Test isotope check distinguishes mass numbers from bracket charges/H."""
        from smartclass.helpers.check_smiles_contains_no_isotope import (
            check_smiles_contains_no_isotope,
        )

        for smi in ("[CH2]", "[NH2]", "[Fe+2]", "[O-2]", "CCO"):
            self.assertTrue(check_smiles_contains_no_isotope(smi), smi)
        for smi in ("[13C]C", "[2H]O", "", None):
            self.assertFalse(check_smiles_contains_no_isotope(smi), repr(smi))

    def test_inchi_layer_check_and_remove_terminal_layers(self):
        """Test checking and removing terminal /h, /s, and /b InChI layers."""
        from smartclass.chem.helpers.check_layers_from_inchi import (
            check_layers_from_inchi,
        )
        from smartclass.chem.helpers.remove_layers_from_inchi import (
            remove_layers_from_inchi,
        )

        inchi_h = "InChI=1S/H2O/h1H2"
        self.assertTrue(check_layers_from_inchi(inchi_h, ["h"]))
        self.assertEqual(remove_layers_from_inchi(inchi_h, ["h"]), "InChI=1S/H2O")

        inchi_s = "InChI=1S/C3H7NO2/c1-2(4)3(5)6/h2H,4H2,1H3,(H,5,6)/t2-/m0/s1"
        self.assertTrue(check_layers_from_inchi(inchi_s, ["s"]))
        self.assertEqual(
            remove_layers_from_inchi(inchi_s, ["s"]),
            "InChI=1S/C3H7NO2/c1-2(4)3(5)6/h2H,4H2,1H3,(H,5,6)/t2-/m0",
        )

        inchi_b = "InChI=1S/C4H8/c1-3-4-2/h3-4H,1-2H3/b4-3+"
        self.assertTrue(check_layers_from_inchi(inchi_b, ["b"]))
        self.assertEqual(
            remove_layers_from_inchi(inchi_b, ["b"]),
            "InChI=1S/C4H8/c1-3-4-2/h3-4H,1-2H3",
        )

        self.assertFalse(check_layers_from_inchi(None, ["h"]))
        self.assertEqual(remove_layers_from_inchi(None, ["h"]), "")

    def test_fix_inchi_tautomerization_rules_and_conservation(self):
        """Test tautomer rewrites preserve formula and produce zero radicals."""
        from rdkit import Chem
        from rdkit.Chem.Descriptors import NumRadicalElectrons
        from rdkit.Chem.rdMolDescriptors import CalcMolFormula

        from smartclass.chem.helpers.fix_inchi_tautomerization import (
            fix_inchi_tautomerization,
        )

        changed_cases = {
            "OC=N": "NC=O",
            "C=CO": "CC=O",
            "CC=C(O)C": "CCC(C)=O",
            "CC(C)=C(O)C": "CC(=O)C(C)C",
            "C=CS": "CC=S",
            "CC=C(S)C": "CCC(C)=S",
            "CC(C)=C(S)C": "CC(=S)C(C)C",
        }
        for src, expected in changed_cases.items():
            out = fix_inchi_tautomerization(src)
            self.assertEqual(out, expected, src)
            m_src = Chem.MolFromSmiles(src)
            m_out = Chem.MolFromSmiles(out)
            assert m_src is not None and m_out is not None
            self.assertEqual(CalcMolFormula(m_out), CalcMolFormula(m_src), src)
            self.assertEqual(NumRadicalElectrons(m_out), 0, src)

        unchanged_cases = ("C=C(O)N", "O=CC=C(O)C", "Oc1ccccc1", "OC=C(O)C")
        for src in unchanged_cases:
            out = fix_inchi_tautomerization(src)
            self.assertEqual(out, src, src)
            m_out = Chem.MolFromSmiles(out)
            assert m_out is not None
            self.assertEqual(NumRadicalElectrons(m_out), 0, src)

    def test_check_missing_stereochemistry_restores_global_flags(self):
        """RDKit global stereo flags are restored even after checking."""
        from rdkit import Chem

        from smartclass.chem.helpers.check_missing_stereochemistry import (
            check_missing_stereochemistry,
        )

        orig_nontetra = Chem.GetAllowNontetrahedralChirality()
        orig_legacy = Chem.GetUseLegacyStereoPerception()
        try:
            Chem.SetAllowNontetrahedralChirality(True)
            Chem.SetUseLegacyStereoPerception(True)
            self.assertTrue(check_missing_stereochemistry("NC(C)C(=O)O"))
            self.assertTrue(Chem.GetAllowNontetrahedralChirality())
            self.assertTrue(Chem.GetUseLegacyStereoPerception())

            Chem.SetAllowNontetrahedralChirality(False)
            Chem.SetUseLegacyStereoPerception(False)
            self.assertFalse(
                check_missing_stereochemistry("N[C@@H](C)C(=O)O", use_legacy=True),
            )
            self.assertFalse(Chem.GetAllowNontetrahedralChirality())
            self.assertFalse(Chem.GetUseLegacyStereoPerception())
        finally:
            Chem.SetAllowNontetrahedralChirality(orig_nontetra)
            Chem.SetUseLegacyStereoPerception(orig_legacy)


class TestIOAndChebiResources(unittest.TestCase):
    """Test I/O helpers and ChEBI extraction/matching."""

    def test_export_results_heterogeneous_keys_and_uppercase_tsv(self):
        """export_results merges keys in first-seen order and handles .TSV."""
        from smartclass.io.export_results import export_results

        with tempfile.TemporaryDirectory() as tmpdir:
            out = Path(tmpdir) / "RESULT.TSV"
            export_results(
                out,
                [
                    {"qid": "Q1", "P2067": "+18U483261"},
                    {"qid": "Q2", "qal1013": "Q3297559", "S887": "Q113907573"},
                ],
            )
            lines = out.read_text(encoding="utf-8").splitlines()
            self.assertEqual(lines[0], "qid\tP2067\tqal1013\tS887")
            self.assertEqual(lines[1], "Q1\t+18U483261\t\t")
            self.assertEqual(lines[2], "Q2\t\tQ3297559\tQ113907573")

    def test_load_smiles_filtering_dedup_order_and_limits(self):
        """load_smiles filters blanks, deduplicates before limit, and validates limit."""
        from smartclass.exceptions import DataLoadingError
        from smartclass.io.load_smiles import load_smiles

        with tempfile.TemporaryDirectory() as tmpdir:
            tsv = Path(tmpdir) / "mols.tsv"
            tsv.write_text(
                "smiles\n\n   \nCCO\nCCO\nCC(=O)O\nO\n",
                encoding="utf-8",
            )
            self.assertEqual(load_smiles(tsv, limit=2), ["CCO", "CC(=O)O"])
            self.assertEqual(load_smiles(tsv, limit=0), [])
            with self.assertRaises(DataLoadingError):
                load_smiles(tsv, limit=-1)

    def test_load_pkg_chemical_hierarchy(self):
        """Hierarchy loader handles headers, empty files, roots, and deduplication."""
        from smartclass.io.load_pkg_chemical_hierarchy import (
            load_pkg_chemical_hierarchy,
        )

        with tempfile.TemporaryDirectory() as tmpdir:
            empty = Path(tmpdir) / "empty.tsv"
            empty.write_text("", encoding="utf-8")
            self.assertEqual(load_pkg_chemical_hierarchy(empty), {})

            tax = Path(tmpdir) / "tax.tsv"
            tax.write_text(
                "class\tparent\tlabel\n"
                "child_a\troot\tA\n"
                "child_a\troot\tA dup\n"
                "child_b\troot\tB\n"
                "grandchild\tchild_a\tG\n",
                encoding="utf-8",
            )
            hier = load_pkg_chemical_hierarchy(tax)
            self.assertEqual(hier["root"], ["child_a", "child_b"])
            self.assertEqual(hier["child_a"], ["grandchild"])
            self.assertEqual(hier["child_b"], [])
            self.assertEqual(hier["grandchild"], [])

    def test_load_json_from_url_uses_pooch_retrieve(self):
        """load_json_from_url fetches JSON via pooch.retrieve and handles errors."""
        from unittest.mock import patch

        from smartclass.config import Config
        from smartclass.io.load_json_from_url import load_json_from_url

        with tempfile.TemporaryDirectory() as tmpdir:
            cached = Path(tmpdir) / "sample.json"
            cached.write_text('{"ok": true}', encoding="utf-8")
            cfg = Config(cache_dir=Path(tmpdir))
            with (
                patch(
                    "smartclass.io.load_json_from_url.get_config",
                    return_value=cfg,
                ),
                patch(
                    "smartclass.io.load_json_from_url.pooch.retrieve",
                    return_value=str(cached),
                ) as mock_retrieve,
            ):
                data = load_json_from_url("https://example.org/sample.json")
                self.assertEqual(data, {"ok": True})
                mock_retrieve.assert_called_once()

    def test_extract_chebi_multi_parent_typedef_and_comments(self):
        """extract_chebi keeps multi-parent is_a, strips comments, skips [Typedef]."""
        import csv

        from smartclass.resources.chebi.extract_chebi import extract_chebi

        obo_content = (
            "[Term]\n"
            "id: CHEBI:100 ! example comment\n"
            'property_value: http://purl.obolibrary.org/obo/chebi/inchikey "AAAA-BBBB-C" xsd:string\n'
            "is_a: CHEBI:1 ! parent one\n"
            "is_a: CHEBI:2 ! parent two\n"
            "\n"
            "[Typedef]\n"
            "id: has_role\n"
            "is_a: CHEBI:999 ! must be ignored\n"
            "\n"
            "[Term]\n"
            "id: CHEBI:200\n"
            "is_a: CHEBI:100\n"
        )
        with tempfile.TemporaryDirectory() as tmpdir:
            obo = Path(tmpdir) / "chebi.obo"
            out = Path(tmpdir) / "out.tsv"
            obo.write_text(obo_content, encoding="utf-8")
            extract_chebi(str(obo), str(out))

            with open(out, encoding="utf-8") as handle:
                rows = list(csv.DictReader(handle, delimiter="\t"))
            self.assertEqual(
                rows,
                [
                    {"id": "100", "inchikey": "AAAA-BBBB-C", "parent": "1;2"},
                    {"id": "200", "inchikey": "", "parent": "100"},
                ],
            )

    def test_match_chebi_two_rows_orient_row(self):
        """match_chebi builds matched DataFrame with orient='row' and joins correctly."""
        import gzip
        from zipfile import ZipFile

        import polars
        from rdkit import Chem

        from smartclass.resources.chebi.match_chebi import match_chebi

        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            zip_path = tmp / "chebi.zip"
            csv_name = "ann.csv"
            with ZipFile(zip_path, "w") as zf:
                zf.writestr(
                    csv_name,
                    "CompoundID,Smiles,ChemOntID,ParentName\n"
                    "16236,CHEMONTID:0001,Alcohols,Drop1\n"
                    "15377,CHEMONTID:0002,Water,Drop2\n",
                )

            sdf_path = tmp / "chebi.sdf.gz"
            with gzip.open(sdf_path, "wt", encoding="utf-8") as gz:
                for cid, smi in (("CHEBI:16236", "CCO"), ("CHEBI:15377", "O")):
                    mol = Chem.MolFromSmiles(smi)
                    assert mol is not None
                    mol.SetProp("ChEBI ID", cid)
                    gz.write(Chem.MolToMolBlock(mol))
                    gz.write(">  <ChEBI ID>\n")
                    gz.write(f"{cid}\n\n$$$$\n")

            out = tmp / "matched.tsv"
            match_chebi(str(zip_path), csv_name, str(sdf_path), str(out))
            df = polars.read_csv(out, separator="\t")
            self.assertEqual(len(df), 2)
            self.assertEqual(set(df["smiles"].to_list()), {"CCO", "O"})
            self.assertEqual(set(df["ParentName"].to_list()), {"Alcohols", "Water"})


class TestRemainingHelpersAndChemHelpers(unittest.TestCase):
    """Cover remaining helper and chem.helpers edge cases."""

    def test_combine_single_str_sample_negative_and_split_empty(self):
        """combine_csv_files accepts str; sample_list rejects < 0; split_csv handles empty."""
        import polars

        from smartclass.helpers.combine_csv_files import combine_csv_files
        from smartclass.helpers.sample_list import sample_list
        from smartclass.helpers.split_csv import split_csv

        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            src = tmp / "one.tsv"
            out = tmp / "out.tsv"
            src.write_text("x\n7\n", encoding="utf-8")
            combine_csv_files(str(src), str(out))
            self.assertEqual(polars.read_csv(out, separator="\t")["x"].to_list(), [7])

            empty = tmp / "empty.csv"
            empty.write_text("", encoding="utf-8")
            split_dir = tmp / "splits"
            split_csv(str(empty), str(split_dir))
            self.assertFalse(list(split_dir.glob("split_*")))

        with self.assertRaises(ValueError):
            sample_list([1, 2], max_samples=-1)

    def test_convert_classyfire_dict(self):
        """convert_classyfire_dict extracts non-empty chemont_id entries into nested dir."""
        import json

        from smartclass.helpers.convert_classyfire_dict import convert_classyfire_dict

        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            src = tmp / "cf.json"
            dst = tmp / "nested" / "ids.txt"
            src.write_text(
                json.dumps([
                    {"chemont_id": "CHEMONTID:0000001"},
                    {"other": "missing"},
                    {"chemont_id": ""},
                    {"chemont_id": "CHEMONTID:0000002"},
                ]),
                encoding="utf-8",
            )
            convert_classyfire_dict(str(src), str(dst))
            self.assertEqual(
                dst.read_text(encoding="utf-8").splitlines(),
                ["CHEMONTID:0000001", "CHEMONTID:0000002"],
            )

    def test_get_exact_relationships(self):
        """get_exact_relationships validates .obo presence and extracts EXACT ChEBI synonyms."""
        from zipfile import ZipFile

        from smartclass.exceptions import DataLoadingError
        from smartclass.helpers.get_exact_relationships import get_exact_relationships

        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            no_obo = tmp / "no_obo.zip"
            with ZipFile(no_obo, "w") as zf:
                zf.writestr("dir/", "")
                zf.writestr("readme.txt", "hello")
                zf.writestr("__MACOSX/._ghost.obo", "ignored")
            with self.assertRaises(DataLoadingError):
                get_exact_relationships(str(no_obo))

            valid_zip = tmp / "chemont.zip"
            obo_text = (
                "format-version: 1.2\n"
                "\n"
                "[Term]\n"
                "id: CHEMONTID:0000001\n"
                "name: Alcohols\n"
                'synonym: "ethanol" EXACT ChEBI_TERM [CHEBI:16236]\n'
                'synonym: "x" EXACT []\n'
                'synonym: "broad" BROAD ChEBI_TERM [CHEBI:999]\n'
                "\n"
                "[Typedef]\n"
                "id: rel\n"
                'synonym: "skip" EXACT ChEBI_TERM [CHEBI:123]\n'
            )
            with ZipFile(valid_zip, "w") as zf:
                zf.writestr("chemont.obo", obo_text)
            self.assertEqual(
                get_exact_relationships(str(valid_zip)),
                {"CHEMONTID:0000001": [("ethanol", "16236")]},
            )

    def test_read_query_local_and_http(self):
        """read_query reads local files, fetches URLs with User-Agent, and raises DataLoadingError."""
        import requests_mock

        from smartclass.config import get_config
        from smartclass.exceptions import DataLoadingError
        from smartclass.helpers.read_query import read_query

        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            rq = tmp / "q.rq"
            rq.write_text("SELECT * WHERE { ?s ?p ?o }", encoding="utf-8")
            self.assertEqual(read_query(rq), "SELECT * WHERE { ?s ?p ?o }")
            self.assertEqual(read_query(str(rq)), "SELECT * WHERE { ?s ?p ?o }")

            with self.assertRaises(DataLoadingError):
                read_query(tmp / "missing.rq")
            with self.assertRaises(DataLoadingError):
                read_query(tmp)

        with requests_mock.Mocker() as mock:
            mock.get("https://example.org/q.rq", text="SELECT 1", status_code=200)
            self.assertEqual(read_query("https://example.org/q.rq"), "SELECT 1")
            assert mock.last_request is not None
            self.assertEqual(
                mock.last_request.headers["User-Agent"],
                get_config().user_agent,
            )

            mock.get("https://example.org/err.rq", status_code=500)
            with self.assertRaises(DataLoadingError):
                read_query("https://example.org/err.rq")

    def test_canonicalize_smarts_check_mol_and_standardize(self):
        """Cover canonicalize_smarts, check_mol, standardize, and atom/bond helpers."""
        from typing import Any, cast

        from rdkit import Chem

        from smartclass.chem.helpers.canonicalize_smarts import canonicalize_smarts
        from smartclass.chem.helpers.check_missing_stereochemistry import (
            check_missing_stereochemistry,
        )
        from smartclass.chem.helpers.check_mol import check_mol
        from smartclass.chem.helpers.get_num_atoms_bonds import get_num_atoms_bonds
        from smartclass.chem.helpers.get_num_matched_atoms_bonds import (
            get_num_matched_atoms_bonds,
        )
        from smartclass.chem.helpers.standardize import standardize
        from smartclass.exceptions import InvalidInputError

        c1 = canonicalize_smarts("[CX4][OX2H]")
        c2 = canonicalize_smarts("[OX2H][CX4]")
        self.assertEqual(c1, c2)
        self.assertEqual(c1, "[O;X2;H1][C;X4]")
        mapped = canonicalize_smarts("[C:1]-[O:2]", return_mapping=True)
        self.assertIsNotNone(mapped)
        with self.assertLogs(
            "smartclass.chem.helpers.canonicalize_smarts",
            level="ERROR",
        ):
            self.assertIsNone(canonicalize_smarts("INVALID_SMARTS"))

        self.assertIsNone(check_missing_stereochemistry(None))
        self.assertIsNone(check_missing_stereochemistry(""))

        self.assertEqual(check_mol(None), (None, ["Molecule is None"]))
        ethanol = Chem.MolFromSmiles("CCO")
        propanol = Chem.MolFromSmiles("CCCO")
        propane = Chem.MolFromSmiles("CCC")
        assert ethanol is not None and propanol is not None and propane is not None
        self.assertEqual(check_mol(ethanol)[1], [])

        bad_kekule = Chem.MolFromSmiles("c1cccc1", sanitize=False)
        _, kekule_errs = check_mol(bad_kekule)
        self.assertTrue(kekule_errs[0].startswith("Kekulization error:"))

        bad_val = Chem.MolFromSmiles("C(C)(C)(C)(C)C", sanitize=False)
        _, val_errs = check_mol(bad_val)
        self.assertTrue(val_errs[0].startswith("Sanitization error:"))

        with self.assertRaises(InvalidInputError):
            get_num_atoms_bonds(cast(Any, None))
        with self.assertRaises(InvalidInputError):
            get_num_matched_atoms_bonds(None, ethanol)
        with self.assertRaises(InvalidInputError):
            get_num_matched_atoms_bonds(ethanol, None)
        self.assertEqual(get_num_matched_atoms_bonds(ethanol, propanol), 5)
        self.assertEqual(get_num_matched_atoms_bonds(ethanol, propane, timeout=5), 5)

        self.assertIsNone(standardize(None))
        self.assertIsNone(standardize(""))
        self.assertEqual(standardize("OCC"), "CCO")
        self.assertEqual(standardize("O=N(=O)c1ccccc1"), "O=[N+]([O-])c1ccccc1")
        self.assertIsNone(standardize("INVALID_SMILES"))

    def test_enumerate_structures_and_tautomer_edge_cases(self):
        """Cover S-group/variation enumeration failures and tautomerization guards."""
        from unittest.mock import patch

        from rdkit import Chem

        from smartclass.chem.helpers.enumerate_structures import enumerate_structures
        from smartclass.chem.helpers.fix_inchi_tautomerization import (
            fix_inchi_tautomerization,
        )

        sru_mol = Chem.MolFromSmiles("CC |Sg:n:0,1:n:ht|")
        assert sru_mol is not None
        with self.assertLogs(
            "smartclass.chem.helpers.enumerate_structures",
            level="WARNING",
        ):
            self.assertEqual(enumerate_structures(sru_mol), [sru_mol])

        bad_var_mol = Chem.MolFromSmiles("c1ccccc1.C* |m:7:0.1.2.3.4.5|")
        assert bad_var_mol is not None
        bad_var_mol.GetBondWithIdx(5).SetProp("_MolFileBondEndPts", "(6 1 2 99 4 5 6)")
        with self.assertLogs(
            "smartclass.chem.helpers.enumerate_structures",
            level="DEBUG",
        ):
            self.assertEqual(enumerate_structures(bad_var_mol), [bad_var_mol])

        self.assertIsNone(fix_inchi_tautomerization(None))
        self.assertIsNone(fix_inchi_tautomerization(""))
        self.assertEqual(fix_inchi_tautomerization("C=CO.[Na+]"), "C=CO.[Na+]")
        self.assertEqual(fix_inchi_tautomerization("[13CH2]=CO"), "[13CH2]=CO")
        self.assertEqual(fix_inchi_tautomerization("INVALID_SMILES"), "INVALID_SMILES")
        self.assertEqual(
            fix_inchi_tautomerization("C=C(O)CCC=CO", max_iter=1),
            "CC(=O)CCC=CO",
        )
        # 4-coordinate iminol matches target SMARTS but not CD3 reaction reactant
        self.assertEqual(
            fix_inchi_tautomerization("N=C(O)(C)->[Fe]"),
            "N=C(O)(C)->[Fe]",
        )
        with patch(
            "smartclass.chem.helpers.fix_inchi_tautomerization.Chem.SanitizeMol",
            side_effect=ValueError("bad valence"),
        ):
            self.assertEqual(fix_inchi_tautomerization("OC=N"), "OC=N")


class TestHelpersMutationHardening(unittest.TestCase):
    """Kill mutation survivors in helpers and chem.helpers."""

    def test_download_file_size_boundary_and_pooch_kwargs(self) -> None:
        """0-byte file re-downloads; 1-byte file skips; pooch kwargs and NetworkError attrs checked."""
        from unittest.mock import patch

        from requests.exceptions import RequestException

        from smartclass.config import get_config
        from smartclass.exceptions import NetworkError
        from smartclass.helpers.download_file_if_not_exists import (
            download_file_if_not_exists,
        )

        cfg = get_config()
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            one_byte = tmp / "one.bin"
            one_byte.write_bytes(b"x")
            with patch(
                "smartclass.helpers.download_file_if_not_exists.pooch.retrieve",
            ) as mock_ret:
                download_file_if_not_exists("https://example.org/a", str(one_byte))
                mock_ret.assert_not_called()

            zero_byte = tmp / "zero.bin"
            zero_byte.write_bytes(b"")
            nested = tmp / "a" / "b" / "file.bin"
            with (
                patch(
                    "smartclass.helpers.download_file_if_not_exists.pooch.retrieve",
                    return_value=str(zero_byte),
                ) as mock_ret,
                patch(
                    "smartclass.helpers.download_file_if_not_exists.pooch.HTTPDownloader",
                ) as mock_dl_cls,
            ):
                download_file_if_not_exists(
                    "https://example.org/z",
                    str(zero_byte),
                    known_hash="sha256:abc",
                )
                mock_dl_cls.assert_called_once_with(
                    timeout=cfg.http_timeout,
                    headers={"User-Agent": cfg.user_agent},
                )
                self.assertEqual(
                    mock_ret.call_args.kwargs["url"],
                    "https://example.org/z",
                )
                self.assertEqual(mock_ret.call_args.kwargs["known_hash"], "sha256:abc")
                self.assertEqual(mock_ret.call_args.kwargs["fname"], "zero.bin")
                self.assertEqual(mock_ret.call_args.kwargs["path"], str(tmp))

                download_file_if_not_exists("https://example.org/n", str(nested))
                download_file_if_not_exists("https://example.org/n", str(nested))
                self.assertTrue(nested.parent.is_dir())

            with (
                patch(
                    "smartclass.helpers.download_file_if_not_exists.pooch.retrieve",
                    side_effect=RequestException("drop"),
                ),
                self.assertRaises(NetworkError) as ctx,
            ):
                download_file_if_not_exists(
                    "https://example.org/fail",
                    str(tmp / "f.bin"),
                )
            self.assertEqual(ctx.exception.url, "https://example.org/fail")
            self.assertIn("drop", str(ctx.exception))

    def test_combine_split_relationships_sample_and_formula(self) -> None:
        """Verify separators, diagonal_relaxed concat, split TSV/min=1, OBO outside Term, and formula join."""
        from unittest.mock import patch
        from zipfile import ZipFile

        import polars

        from smartclass.config import get_config
        from smartclass.exceptions import DataLoadingError
        from smartclass.helpers.combine_csv_files import combine_csv_files
        from smartclass.helpers.convert_chemical_formula import convert_chemical_formula
        from smartclass.helpers.get_exact_relationships import get_exact_relationships
        from smartclass.helpers.read_query import read_query
        from smartclass.helpers.sample_list import sample_list
        from smartclass.helpers.split_csv import split_csv

        self.assertEqual(sample_list([1, 2], max_samples=0), [])
        self.assertEqual(convert_chemical_formula("Fe+12"), "Fe¹²⁺")

        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            f1 = tmp / "F1.CSV"
            f2 = tmp / "f2.csv"
            out_tsv = tmp / "x" / "y" / "combined.tsv"
            f1.write_text("a,b\n1,2\n", encoding="utf-8")
            f2.write_text("a,c\n3,4\n", encoding="utf-8")
            combine_csv_files([str(f1), str(f2)], str(out_tsv))
            combine_csv_files([str(f1), str(f2)], str(out_tsv))
            df = polars.read_csv(out_tsv, separator="\t")
            self.assertEqual(set(df.columns), {"a", "b", "c"})
            self.assertEqual(len(df), 2)

            # Empty input error mentions input_files
            with self.assertRaises(ValueError) as ctx_empty:
                combine_csv_files([], str(tmp / "e.tsv"))
            self.assertIn("input_files", str(ctx_empty.exception))

            # split_csv with TSV delimiter and lines_per_file=1
            tsv_in = tmp / "in.tsv"
            tsv_in.write_text("a\tb\n1\t2\n3\t4\n", encoding="utf-8")
            split_dir = tmp / "s_out"
            split_csv(str(tsv_in), str(split_dir), lines_per_file=1, delimiter="\t")
            split_csv(str(tsv_in), str(split_dir), lines_per_file=1, delimiter="\t")
            self.assertEqual(
                (split_dir / "split_1.tsv").read_text(encoding="utf-8").splitlines(),
                ["a\tb", "1\t2"],
            )
            self.assertEqual(
                (split_dir / "split_2.tsv").read_text(encoding="utf-8").splitlines(),
                ["a\tb", "3\t4"],
            )
            with self.assertRaises(ValueError) as ctx_lpf:
                split_csv(str(tsv_in), str(split_dir), lines_per_file=0)
            self.assertIn("lines_per_file", str(ctx_lpf.exception))

            # get_exact_relationships ignores synonym outside [Term] and splits id once
            zpath = tmp / "edge.zip"
            obo = (
                'synonym: "orphan" EXACT ChEBI_TERM [CHEBI:1]\n'
                "[Term]\n"
                "id: CHEMONTID:0000007: extra\n"
                'synonym: "water" EXACT ChEBI_TERM [CHEBI:15377]\n'
            )
            with ZipFile(zpath, "w") as zf:
                zf.writestr("edge.obo", obo)
            self.assertEqual(
                get_exact_relationships(str(zpath)),
                {"CHEMONTID:0000007: extra": [("water", "15377")]},
            )

            no_obo = tmp / "none.zip"
            with ZipFile(no_obo, "w") as zf:
                zf.writestr("a.txt", "x")
            with self.assertRaises(DataLoadingError) as ctx_no_obo:
                get_exact_relationships(str(no_obo))
            self.assertEqual(ctx_no_obo.exception.source, str(no_obo))
            self.assertIn(".obo", str(ctx_no_obo.exception))

        # read_query forwards timeout=config.http_timeout
        import requests_mock

        with (
            requests_mock.Mocker() as mock,
            patch(
                "smartclass.helpers.read_query.requests.get",
                wraps=__import__("requests").get,
            ) as spy_get,
        ):
            mock.get("http://example.org/q.rq", text="SELECT 1")
            self.assertEqual(read_query("http://example.org/q.rq"), "SELECT 1")
            self.assertEqual(
                spy_get.call_args.kwargs["timeout"],
                get_config().http_timeout,
            )

    def test_chem_helpers_mutation_hardening(self) -> None:
        """Verify query feature props, CompareAny bond matching, stereo defaults, and error attrs."""
        from typing import Any, cast

        from rdkit import Chem

        from smartclass.chem.helpers.canonicalize_smarts import canonicalize_smarts
        from smartclass.chem.helpers.enumerate_structures import (
            _has_query_enumeration_features,
        )
        from smartclass.chem.helpers.fix_inchi_tautomerization import (
            fix_inchi_tautomerization,
        )
        from smartclass.chem.helpers.get_num_atoms_bonds import get_num_atoms_bonds
        from smartclass.chem.helpers.get_num_matched_atoms_bonds import (
            get_num_matched_atoms_bonds,
        )
        from smartclass.exceptions import InvalidInputError

        # Default return_mapping=False returns str, not tuple
        self.assertIsInstance(canonicalize_smarts("[CX4][OX2H]"), str)

        # _has_query_enumeration_features checks _MolFileRLabel OR atomLabel
        m_r = Chem.MolFromSmiles("C*")
        m_l = Chem.MolFromSmiles("C*")
        m_plain = Chem.MolFromSmiles("CC")
        assert m_r is not None and m_l is not None and m_plain is not None
        m_r.GetAtomWithIdx(1).SetProp("_MolFileRLabel", "1")
        m_l.GetAtomWithIdx(1).SetProp("atomLabel", "R1")
        self.assertTrue(_has_query_enumeration_features(m_r))
        self.assertTrue(_has_query_enumeration_features(m_l))
        self.assertFalse(_has_query_enumeration_features(m_plain))

        # Chiral iminol preserves @ with default isomeric=True
        taut = fix_inchi_tautomerization("OC(=N)C[C@H](C)O")
        assert taut is not None
        self.assertIn("@", taut)
        self.assertIn("=O", taut)

        # CompareAny matches C=C and CC as 2 atoms + 1 bond = 3
        ethene = Chem.MolFromSmiles("C=C")
        ethane = Chem.MolFromSmiles("CC")
        assert ethene is not None and ethane is not None
        self.assertEqual(get_num_matched_atoms_bonds(ethene, ethane), 3)

        with self.assertRaises(InvalidInputError) as ctx_ab:
            get_num_atoms_bonds(cast(Any, None))
        self.assertEqual(ctx_ab.exception.parameter, "mol")
        self.assertTrue(ctx_ab.exception.reason)

        with self.assertRaises(InvalidInputError) as ctx_mab:
            get_num_matched_atoms_bonds(None, ethane)
        self.assertEqual(ctx_mab.exception.parameter, "mol_1/mol_2")
        self.assertTrue(ctx_mab.exception.reason)


if __name__ == "__main__":
    unittest.main()
