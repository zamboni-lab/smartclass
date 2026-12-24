"""Tests for class-to-superclass hierarchy inference (Issue #4)."""

from __future__ import annotations

import csv
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from click.testing import CliRunner

from smartclass.chem.classification.improve_class_hierarchy import (
    _collect_ancestors,
    _load_existing_parents,
    build_subclass_quickstatements,
    classify_classes,
    improve_class_hierarchy,
    parse_class_pattern,
)
from smartclass.cli import main as cli_main
from smartclass.config import Config, reset_config
from smartclass.exceptions import InvalidInputError


class TestImproveClassHierarchy(unittest.TestCase):
    """Test pattern parsing, hierarchy inference, ancestor refinement, and export."""

    def tearDown(self) -> None:
        reset_config()

    def test_parse_class_pattern_smiles_smarts_cxsmarts_and_invalid(self) -> None:
        """parse_class_pattern parses SMILES, SMARTS, CXSMARTS, and returns (None, None) for invalid."""
        t_smiles, q_smiles = parse_class_pattern("Cc1ccccc1O")
        self.assertIsNotNone(t_smiles)
        self.assertIsNotNone(q_smiles)

        t_smarts, q_smarts = parse_class_pattern("[CX4][OX2H]")
        self.assertIsNotNone(t_smarts)
        self.assertIsNotNone(q_smarts)

        t_cx, q_cx = parse_class_pattern(
            "[*]c1nc2ncccc2[nH]1 |$CAL_p;;;;;;;;;$|",
        )
        self.assertIsNotNone(t_cx)
        self.assertIsNotNone(q_cx)

        self.assertEqual(parse_class_pattern("[INVALID_@@@"), (None, None))

    def test_collect_ancestors_chain_diamond_and_cycle(self) -> None:
        """_collect_ancestors finds strict ancestors safely in diamonds and cycles."""
        parents = {
            "A": {"B", "C"},
            "B": {"D"},
            "C": {"D"},
            "D": {"A"},  # cycle back to A
        }
        self.assertEqual(_collect_ancestors("A", parents), {"B", "C", "D"})
        self.assertEqual(_collect_ancestors("Z", parents), set())

    def test_load_existing_parents_tsv_and_csv(self) -> None:
        """_load_existing_parents handles TSV, CSV, URI prefixes, nulls, blanks, and self-edges."""
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            tsv = tmp / "tax.tsv"
            tsv.write_text(
                "class\tparent\n"
                "http://www.wikidata.org/entity/Q1\thttp://www.wikidata.org/entity/Q2\n"
                "Q1\tQ1\n"
                "Q3\t\n"
                "\tQ2\n",
                encoding="utf-8",
            )
            self.assertEqual(_load_existing_parents(tsv), {"Q1": {"Q2"}})

            csv_path = tmp / "tax.csv"
            csv_path.write_text(
                "class,parent\nQ10,Q20\nQ10,Q30\n",
                encoding="utf-8",
            )
            self.assertEqual(_load_existing_parents(csv_path), {"Q10": {"Q20", "Q30"}})

    def test_classify_classes_closest_reciprocal_and_existing_filtering(self) -> None:
        """classify_classes prefers closest superclass, drops reciprocal ties, and skips existing edges."""
        classes = {
            "Q_METHYLPHENOL": ["Cc1ccccc1O"],
            "Q_BENZENE": ["c1ccccc1"],
            "Q_PHENOL": ["c1ccccc1O"],
            "Q_BENZENE_DUP": ["c1ccccc1"],
            "Q_INVALID": ["[BAD_SMARTS"],
        }
        closest = classify_classes(classes)
        self.assertEqual(
            [(r["subclass_id"], r["superclass_id"]) for r in closest],
            [
                ("Q_METHYLPHENOL", "Q_PHENOL"),
                ("Q_PHENOL", "Q_BENZENE"),
                ("Q_PHENOL", "Q_BENZENE_DUP"),
            ],
        )

        # Multiple patterns per class choose highest matched_ab pattern even when a smaller pattern follows
        multi = classify_classes(
            {
                "Q_SUB": ["[BAD_SMARTS", "Cc1ccccc1O"],
                "Q_SUP": ["[BAD_SMARTS", "c1ccccc1", "c1ccccc1O", "c1ccccc1"],
            },
        )
        self.assertEqual(len(multi), 1)
        self.assertEqual(multi[0]["superclass_pattern"], "c1ccccc1O")
        self.assertEqual(multi[0]["subclass_pattern"], "Cc1ccccc1O")

        # closest_only=False keeps both phenol and benzene for methylphenol
        all_matches = classify_classes(
            {
                "Q_METHYLPHENOL": ["Cc1ccccc1O"],
                "Q_PHENOL": ["c1ccccc1O"],
                "Q_BENZENE": ["c1ccccc1"],
            },
            closest_only=False,
        )
        self.assertEqual(
            {(r["subclass_id"], r["superclass_id"]) for r in all_matches},
            {
                ("Q_METHYLPHENOL", "Q_PHENOL"),
                ("Q_METHYLPHENOL", "Q_BENZENE"),
                ("Q_PHENOL", "Q_BENZENE"),
            },
        )

        # exclude_reciprocal=False retains mutual matches
        mutual = classify_classes(
            {"Q_A": ["c1ccccc1"], "Q_B": ["c1ccccc1"]},
            exclude_reciprocal=False,
        )
        self.assertEqual(
            [(r["subclass_id"], r["superclass_id"]) for r in mutual],
            [("Q_A", "Q_B"), ("Q_B", "Q_A")],
        )

        # Custom superclasses mapping & existing_parents skipping
        custom = classify_classes(
            {"Q_METHYLPHENOL": ["Cc1ccccc1O"]},
            superclasses={"Q_PHENOL": ["c1ccccc1O"], "Q_BENZENE": ["c1ccccc1"]},
            existing_parents={"Q_METHYLPHENOL": {"Q_PHENOL"}},
            skip_existing=True,
            closest_only=False,
        )
        self.assertEqual(
            [(r["subclass_id"], r["superclass_id"]) for r in custom],
            [("Q_METHYLPHENOL", "Q_BENZENE")],
        )

        kept_existing = classify_classes(
            {"Q_METHYLPHENOL": ["Cc1ccccc1O"]},
            superclasses={"Q_PHENOL": ["c1ccccc1O"]},
            existing_parents={"Q_METHYLPHENOL": {"Q_PHENOL"}},
            skip_existing=False,
        )
        self.assertEqual(len(kept_existing), 1)

    def test_build_subclass_quickstatements_and_ancestor_refinement(self) -> None:
        """build_subclass_quickstatements emits S887/s8533 and removes redundant ancestor P279 claims."""
        matches = [
            {
                "subclass_id": "http://www.wikidata.org/entity/Q3",
                "subclass_pattern": "Cc1ccccc1O",
                "superclass_id": "http://www.wikidata.org/entity/Q2",
                "superclass_pattern": "c1ccccc1O",
                "subclass_ab": 16,
                "matched_ab": 14,
            },
        ]
        plain = build_subclass_quickstatements(matches)
        self.assertEqual(
            plain,
            [
                {
                    "qid": "Q3",
                    "P279": "Q2",
                    "S887": "Q126909370",
                    "s8533": '"Cc1ccccc1O"',
                },
            ],
        )

        no_source = build_subclass_quickstatements(matches, include_source_value=False)
        self.assertEqual(
            no_source,
            [{"qid": "Q3", "P279": "Q2", "S887": "Q126909370"}],
        )

        # Redundant direct parents Q1 and Q0 are both strict ancestors of Q2
        existing = {
            "Q3": {"Q1", "Q0"},
            "Q2": {"Q1"},
            "Q1": {"Q0"},
        }
        refined = build_subclass_quickstatements(matches, existing_parents=existing)
        self.assertEqual(
            refined,
            [
                {
                    "qid": "Q3",
                    "-P279": "Q0",
                    "P279": "Q2",
                    "S887": "Q126909370",
                    "s8533": '"Cc1ccccc1O"',
                },
                {"qid": "Q3", "-P279": "Q1"},
            ],
        )

    def test_improve_class_hierarchy_export_default_dir_and_empty(self) -> None:
        """improve_class_hierarchy exports TSV/CSV with suffix, uses Config.output_dir, handles empty and invalid suffix."""
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            cls_tsv = tmp / "classes.tsv"
            cls_tsv.write_text(
                "class\tstructure\nQ_MP\tCc1ccccc1O\nQ_PH\tc1ccccc1O\n",
                encoding="utf-8",
            )
            tax_tsv = tmp / "tax.tsv"
            tax_tsv.write_text("class\tparent\nQ_PH\tQ_BENZ\n", encoding="utf-8")

            with self.assertRaises(InvalidInputError):
                improve_class_hierarchy(
                    classes_file=str(cls_tsv),
                    output_suffix="bad/path",
                )

            out_dir = tmp / "out"
            matches = improve_class_hierarchy(
                classes_file=str(cls_tsv),
                taxonomy_file=str(tax_tsv),
                output_dir=out_dir,
                output_suffix="v1",
            )
            self.assertEqual(len(matches), 1)
            self.assertTrue((out_dir / "class_hierarchy_matches_v1.tsv").is_file())
            qs_csv = out_dir / "class_hierarchy_quickstatements_v1.csv"
            with open(qs_csv, encoding="utf-8") as fh:
                rows = list(csv.DictReader(fh))
            self.assertEqual(
                rows,
                [
                    {
                        "qid": "Q_MP",
                        "P279": "Q_PH",
                        "S887": "Q126909370",
                        "s8533": '"Cc1ccccc1O"',
                    },
                ],
            )

            # Default Config.output_dir when output_dir=None
            cfg_out = tmp / "cfg_out"
            with patch(
                "smartclass.chem.classification.improve_class_hierarchy.get_config",
                return_value=Config(output_dir=cfg_out),
            ):
                improve_class_hierarchy(classes_file=str(cls_tsv))
            self.assertTrue((cfg_out / "class_hierarchy_matches.tsv").is_file())
            self.assertTrue(
                (cfg_out / "class_hierarchy_quickstatements.csv").is_file(),
            )

            # No matches -> nothing exported
            empty_tsv = tmp / "empty.tsv"
            empty_tsv.write_text("class\tstructure\nQ1\tCCO\n", encoding="utf-8")
            empty_out = tmp / "empty_out"
            res_empty = improve_class_hierarchy(
                classes_file=str(empty_tsv),
                output_dir=empty_out,
            )
            self.assertEqual(res_empty, [])
            self.assertFalse(empty_out.exists())

    def test_known_ancestors_do_not_yield_new_links(self) -> None:
        """Existing links neither promote a more general parent nor get reversed."""
        classes = {"Q1": ["CCC(=O)OC"], "Q2": ["C(=O)OC"], "Q3": ["C=O"]}
        self.assertEqual(
            classify_classes(classes, existing_parents={"Q1": {"Q2"}, "Q2": {"Q3"}}),
            [],
        )
        transitive = classify_classes(
            classes,
            existing_parents={"Q1": {"Q2"}, "Q2": {"Q3"}},
            closest_only=False,
        )
        self.assertEqual(transitive, [])
        cyclic = classify_classes(
            {"Q2": classes["Q2"], "Q3": classes["Q3"]},
            existing_parents={"Q3": {"Q9"}, "Q9": {"Q2"}},
        )
        self.assertEqual(cyclic, [])

    def test_superclass_must_cover_every_member(self) -> None:
        """A link requires the superclass to follow from what the subclass specifies."""
        acid = "[CX3](=O)[OX2H1]"
        for sub_patterns, sup_patterns, expected in (
            (["CC(=O)[OH]"], [acid], True),
            (["CC(=O)O"], [acid], False),  # esters
            (["CO"], ["[CX4][OX2]"], False),  # acids
            (["CN"], ["[NX3;!$(NC=O)]"], False),  # amides
            (["[#6]C(=O)[#6]"], ["[#6,#7]C(=O)[#6,#7]"], True),
            (["[#6]-[#6]=O"], ["[#6]-,=[#6]~[#8]"], True),
            (["[#6]-[$([OH]),$(N)]"], ["[#6]-*"], True),
            (["[#6,#7]C(=O)[#6]"], ["[#6]C(=O)[#6]"], False),
            (["[#6]-C(=O)-[#7,#8]"], ["[#6]C=O"], True),
            (["[#6]-,=[#6]-[#8]"], ["[#6]-[#6]"], False),
            (["CC(=O)[OH]", "CCN"], [acid], False),  # alternative definition
            (["CC(=O)[OH]", "CCC(=O)[OH]"], [acid], True),
            (["c1ccccc1CC"], ["C*.c1ccccc1 |m:1:2.3.4.5.6.7|"], True),
            (["C1CCCCC1.CC"], ["C*.C1CCCCC1 |m:1:2.3.4.5.6.7|"], False),
        ):
            with self.subTest(sub=sub_patterns, sup=sup_patterns):
                links = classify_classes(
                    {"Q_SUB": sub_patterns},
                    superclasses={"Q_SUP": sup_patterns},
                    exclude_reciprocal=False,
                )
                self.assertEqual(bool(links), expected)

    def test_reference_cites_the_property_the_pattern_came_from(self) -> None:
        """--pattern-source selects the reference of exported P279 statements."""
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            tsv = tmp / "classes.tsv"
            tsv.write_text("class\tstructure\nQ1\tCc1ccccc1O\nQ2\tc1ccccc1O\n")
            for source, reference in (
                ("smarts", {"S887": "Q126909370", "s8533": '"Cc1ccccc1O"'}),
                ("smiles", {"S887": "Q113907573", "s233": '"Cc1ccccc1O"'}),
                ("smiles_isomeric", {"S887": "Q123282952", "s2017": '"Cc1ccccc1O"'}),
                ("cxsmiles", {"S10718": '"Cc1ccccc1O"'}),
            ):
                args = ["-c", str(tsv), "--pattern-source", source]
                res = CliRunner().invoke(
                    cli_main,
                    ["improveclasshierarchy", *args, "--output-dir", str(tmp)],
                )
                self.assertEqual(res.exit_code, 0, res.output)
                with open(tmp / "class_hierarchy_quickstatements.csv") as fh:
                    rows = list(csv.DictReader(fh))
                self.assertEqual(rows, [{"qid": "Q1", "P279": "Q2", **reference}])

            # Without links, files of an earlier run do not survive
            tsv.write_text("class\tstructure\nQ1\tCCO\n")
            improve_class_hierarchy(classes_file=str(tsv), output_dir=tmp)
            self.assertEqual(list(tmp.glob("class_hierarchy_*")), [])

    def test_opposite_configurations_are_not_subclasses(self) -> None:
        """A D-amino acid class is not inferred to be an L-amino acid."""
        l_amino_acid = {"Q_L": ["N[C@@H](C)C(=O)O"]}
        l_phe, d_phe = "N[C@@H](Cc1ccccc1)C(=O)O", "N[C@H](Cc1ccccc1)C(=O)O"
        self.assertEqual(len(classify_classes({"Q_PHE": [l_phe], **l_amino_acid})), 1)
        self.assertEqual(classify_classes({"Q_PHE": [d_phe], **l_amino_acid}), [])


if __name__ == "__main__":
    unittest.main()
