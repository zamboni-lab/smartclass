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
