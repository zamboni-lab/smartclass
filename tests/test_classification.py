"""Tests for core SMARTS chemical classification (`search_classes`)."""

from __future__ import annotations

import tempfile
import unittest
from pathlib import Path

from smartclass.chem.classification.search_classes import search_classes


class TestSearchClasses(unittest.TestCase):
    """Test `search_classes` against hand-checked SMILES/SMARTS pairs."""

    def test_positive_and_negative_smarts_matches(self) -> None:
        """Classify ethanol, acetic acid, acetone, and benzene deterministically."""
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp_path = Path(tmpdir)
            classes_tsv = tmp_path / "classes.tsv"
            classes_tsv.write_text(
                "class\tstructure\n"
                "alcohol\t[CX4][OX2H]\n"
                "carboxylic_acid\t[CX3](=O)[OX2H1]\n"
                "ketone\t[#6][CX3](=O)[#6]\n",
                encoding="utf-8",
            )

            results = search_classes(
                classes_file=str(classes_tsv),
                classes_name_id="class",
                classes_name_smarts="structure",
                closest_only=False,
                include_hierarchy=False,
                smiles=[
                    "CCO",  # ethanol -> alcohol
                    "CC(=O)O",  # acetic acid -> carboxylic_acid
                    "CC(=O)C",  # acetone -> ketone
                    "c1ccccc1",  # benzene -> no match
                ],
                export=False,
            )

        matches_by_ik: dict[str, set[str]] = {}
        for row in results:
            ik = str(row["structure_inchikey"])
            matches_by_ik.setdefault(ik, set()).add(str(row["class_id"]))

        self.assertEqual(
            matches_by_ik,
            {
                "LFQSCWFLJHTTHZ-UHFFFAOYSA-N": {"alcohol"},
                "QTBSBXVTEAMEQO-UHFFFAOYSA-N": {"carboxylic_acid"},
                "CSCPPACGZOOCGX-UHFFFAOYSA-N": {"ketone"},
            },
        )

    def test_closest_only_prefers_more_specific_match(self) -> None:
        """Keep only the highest `matched_ab` match when `closest_only=True`."""
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp_path = Path(tmpdir)
            classes_tsv = tmp_path / "classes.tsv"
            classes_tsv.write_text(
                "class\tstructure\n"
                "hydroxyl_broad\t[OX2H]\n"
                "carboxylic_acid_specific\t[CX3](=O)[OX2H1]\n",
                encoding="utf-8",
            )

            results = search_classes(
                classes_file=str(classes_tsv),
                classes_name_id="class",
                classes_name_smarts="structure",
                closest_only=True,
                include_hierarchy=False,
                smiles=["CC(=O)O"],
                export=False,
            )

        self.assertEqual(len(results), 1)
        self.assertEqual(results[0]["class_id"], "carboxylic_acid_specific")

    def test_cxsmarts_generic_matcher_query_1a(self) -> None:
        """CXSMARTS generic label CAL_p matches cyclohexyl but rejects propyl and phenyl."""
        classes_tsv = (
            Path(__file__).resolve().parent.parent
            / "smartclass"
            / "data"
            / "classes_smarts.tsv"
        )
        results = search_classes(
            classes_file=str(classes_tsv),
            classes_name_id="class_id",
            classes_name_smarts="class_smarts",
            closest_only=False,
            include_hierarchy=False,
            smiles=[
                "C1CCCCC1c1nc2ncccc2[nH]1",  # cyclohexyl -> matches Query_1a
                "CCCc1nc2ncccc2[nH]1",  # propyl -> should not match Query_1a
                "c1ccccc1c1nc2ncccc2[nH]1",  # phenyl -> should not match Query_1a
            ],
            export=False,
        )
        matched_q1a = {
            str(row["structure_inchikey"])
            for row in results
            if row["class_id"] == "Query_1a"
        }
        self.assertEqual(matched_q1a, {"VAXHIKQQKBIVHH-UHFFFAOYSA-N"})


class TestBfsSearchAndCheckClassification(unittest.TestCase):
    """Test BFS traversal edge cases and check_classification validation."""

    def test_bfs_patternless_intermediate_node_and_substruct_library(self) -> None:
        """BFS still searches children of patternless nodes and supports SubstructLibrary."""
        from rdkit.Chem import SubstructMatchParameters, rdSubstructLibrary

        from smartclass.chem.classification.bfs_search_classes_generator import (
            bfs_search_classes_generator,
        )
        from smartclass.chem.conversion.convert_smiles_to_mol import (
            convert_smiles_to_mol,
        )

        lib = rdSubstructLibrary.SubstructLibrary()
        ethanol = convert_smiles_to_mol("CCO")
        assert ethanol is not None
        lib.AddMol(ethanol)

        params = SubstructMatchParameters()
        hierarchy = {
            "root": ["middle_no_smarts"],
            "middle_no_smarts": ["alcohol"],
        }
        classes = [{"alcohol": ["[CX4][OX2H]"]}]

        results = list(
            bfs_search_classes_generator(
                classes=classes,
                structures=lib,
                params=params,
                class_hierarchy=hierarchy,
            ),
        )
        self.assertEqual(len(results), 1)
        self.assertEqual(results[0]["class_id"], "alcohol")

    def test_check_classification_guards(self) -> None:
        """check_classification rejects missing columns and skips < 2 valid mols."""
        from smartclass.chem.classification.check_classification import (
            check_classification,
        )
        from smartclass.exceptions import DataLoadingError

        with tempfile.TemporaryDirectory() as tmpdir:
            bad_tsv = Path(tmpdir) / "bad.tsv"
            bad_tsv.write_text("wrong_col\tother\nfoo\tbar\n", encoding="utf-8")
            with self.assertRaises(DataLoadingError):
                check_classification(classes=("A",), classified_mols=bad_tsv)

            small_tsv = Path(tmpdir) / "small.tsv"
            small_tsv.write_text(
                "ParentName\tsmiles\nSingle\tCCO\nSingle\tINVALID_@@@\n",
                encoding="utf-8",
            )
            res = check_classification(
                classes=("Single", "Missing"),
                classified_mols=small_tsv,
            )
            self.assertEqual(len(res), 2)
            self.assertEqual(res[0]["class"], "Single")
            self.assertEqual(res[0]["n"], 1)
            self.assertEqual(res[0]["class_structure"], "")
            self.assertEqual(res[1]["class"], "Missing")
            self.assertEqual(res[1]["n"], 0)
