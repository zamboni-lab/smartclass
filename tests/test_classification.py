"""Tests for core SMARTS chemical classification (`search_classes`)."""

from __future__ import annotations

import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

from rdkit import Chem
from rdkit.Chem import rdSubstructLibrary

from smartclass.chem.classification.check_classification import check_classification
from smartclass.chem.classification.search_class import search_class
from smartclass.chem.classification.search_classes import (
    _parse_smiles_to_mols,
    classify_mols,
    search_classes,
)
from smartclass.io import load_pkg_mia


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

    def test_bfs_cyclic_hierarchy_terminates_without_duplicates(self) -> None:
        """Cyclic hierarchies terminate and report each matching class once."""
        from rdkit.Chem import SubstructMatchParameters

        from smartclass.chem.classification.bfs_search_classes_generator import (
            bfs_search_classes_generator,
        )
        from smartclass.chem.conversion.convert_smiles_to_mol import (
            convert_smiles_to_mol,
        )

        ethanol = convert_smiles_to_mol("CCO")
        assert ethanol is not None
        hierarchy = {"a": ["b"], "b": ["a"]}
        classes = [{"a": ["[CX4][OX2H]"], "b": ["[OX2H]"]}]
        results = list(
            bfs_search_classes_generator(
                classes=classes,
                structures=[ethanol],
                params=SubstructMatchParameters(),
                class_hierarchy=hierarchy,
            ),
        )
        self.assertEqual([r["class_id"] for r in results], ["a", "b"])

    def test_check_classification_missing_file_mcs_and_sampling(self) -> None:
        """check_classification loads errors, computes MCS, and samples large groups."""
        import polars

        from smartclass.chem.classification.check_classification import (
            check_classification,
            process_classification,
        )
        from smartclass.exceptions import DataLoadingError

        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            with self.assertRaises(DataLoadingError):
                check_classification(
                    classes=("A",),
                    classified_mols=tmp / "missing.tsv",
                )

            alcohols = tmp / "alcohols.tsv"
            alcohols.write_text(
                "ParentName\tsmiles\nAlcohols\tCCO\nAlcohols\tCCCO\nAlcohols\tCCCCO\n",
                encoding="utf-8",
            )
            res = check_classification(
                classes=("Alcohols",),
                classified_mols=alcohols,
                threshold=1.0,
            )
            self.assertEqual(len(res), 1)
            self.assertEqual(res[0]["n"], 3)
            self.assertTrue(res[0]["class_structure"])
            self.assertGreaterEqual(res[0]["structure_ab"], 5)

        df_five = polars.DataFrame({
            "smiles": ["CO", "CCO", "CCCO", "CCCCO", "CCCCCO"],
        })
        with self.assertLogs(
            "smartclass.chem.classification.check_classification",
            level="WARNING",
        ):
            mcs, count = process_classification(
                "Alcohols",
                df_five,
                max_samples=3,
                threshold=1.0,
            )
        self.assertEqual(count, 3)
        self.assertGreaterEqual(mcs.numAtoms, 2)

    def test_search_class_edges_and_null_entries(self) -> None:
        """search_class handles invalid SMARTS, params=None, tie/ordering, and None mols."""
        from typing import Any, cast

        from rdkit.Chem import rdSubstructLibrary

        from smartclass.chem.classification.search_class import search_class
        from smartclass.chem.conversion.convert_smiles_to_mol import (
            convert_smiles_to_mol,
        )

        ethanol = convert_smiles_to_mol("CCO")
        benzene = convert_smiles_to_mol("c1ccccc1")
        acetic = convert_smiles_to_mol("CC(=O)O")
        assert ethanol is not None and benzene is not None and acetic is not None

        self.assertEqual(search_class({"bad": ["[INVALID_SMARTS"]}, [ethanol]), [])
        mixed = search_class(
            {"mixed": ["[INVALID_SMARTS", "[CX4][OX2H]"]},
            [ethanol],
        )
        self.assertEqual(len(mixed), 1)
        self.assertEqual(mixed[0]["class_id"], "mixed")

        # Default params=None uses FilterCatalog fast-reject
        default_res = search_class(
            {"alcohol": ["[CX4][OX2H]"]},
            [ethanol, benzene],
            params=None,
        )
        self.assertEqual(len(default_res), 1)
        self.assertEqual(
            default_res[0]["structure_inchikey"],
            "LFQSCWFLJHTTHZ-UHFFFAOYSA-N",
        )

        # Specific pattern listed before broad pattern retains higher matched_ab
        acid_res = search_class(
            {"acid": ["[CX3](=O)[OX2H1]", "[OX2H]"]},
            [acetic],
        )
        self.assertEqual(len(acid_res), 1)
        self.assertEqual(acid_res[0]["class_structure"], "[CX3](=O)[OX2H1]")
        self.assertEqual(acid_res[0]["matched_ab"], 5)

        # SubstructLibrary returning None for invalid entry is skipped safely
        holder = rdSubstructLibrary.CachedSmilesMolHolder()
        holder.AddSmiles("INVALID_SMILES")
        holder.AddSmiles("CCO")
        lib = rdSubstructLibrary.SubstructLibrary(holder)
        lib_res = search_class({"alcohol": ["[CX4][OX2H]"]}, lib)
        self.assertEqual(len(lib_res), 1)
        self.assertEqual(lib_res[0]["class_id"], "alcohol")

        # List containing None entries is skipped safely
        list_res = search_class(
            {"alcohol": ["[CX4][OX2H]"]},
            cast(Any, [None, ethanol]),
        )
        self.assertEqual(len(list_res), 1)

    def test_search_classes_inputs_defaults_hierarchy_and_fallbacks(self) -> None:
        """search_classes covers header skipping, defaults, nulls, ordering, input file, ChEMBL, and hierarchy."""
        from unittest.mock import patch

        from rdkit.Chem import rdSubstructLibrary

        from smartclass.chem.classification.search_classes import (
            classify_mols,
            export_classification_results,
        )
        from smartclass.chem.conversion.convert_smiles_to_mol import (
            convert_smiles_to_mol,
        )

        # classify_mols empty list fast-return
        self.assertEqual(classify_mols([], [{"alcohol": ["[CX4][OX2H]"]}]), [])

        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            none_dir = tmp / "no_out"
            with self.assertLogs(
                "smartclass.chem.classification.search_classes",
                level="WARNING",
            ):
                export_classification_results([], output_dir=none_dir)
            self.assertFalse(none_dir.exists())

            classes_tsv = tmp / "classes.tsv"
            classes_tsv.write_text(
                "class\tstructure\n"
                "empty_cls\t\n"
                "carboxylic_acid_specific\t[CX3](=O)[OX2H1]\n"
                "hydroxyl_broad\t[OX2H]\n"
                "alcohol\t[CX4][OX2H]\n",
                encoding="utf-8",
            )

            # Header "SMILES" skipped; specific before broad retains specific
            res_hdr = search_classes(
                classes_file=str(classes_tsv),
                closest_only=True,
                include_hierarchy=False,
                smiles=["SMILES", "CC(=O)O"],
                export=False,
            )
            self.assertEqual(len(res_hdr), 1)
            self.assertEqual(res_hdr[0]["class_id"], "carboxylic_acid_specific")

            # Default bundled classes (classes_file=None) and single-string smiles
            res_pkg = search_classes(
                classes_file=None,
                closest_only=False,
                include_hierarchy=False,
                smiles="C1CCCCC1c1nc2ncccc2[nH]1",
                export=False,
            )
            self.assertIn("Query_1a", {r["class_id"] for r in res_pkg})

            import polars

            with patch(
                "smartclass.chem.classification.search_classes.load_pkg_classes",
                return_value=polars.DataFrame({
                    "class_id": ["null_cls", "alcohol"],
                    "class_smarts": [None, "[CX4][OX2H]"],
                }),
            ):
                res_null = search_classes(
                    classes_file=None,
                    closest_only=False,
                    include_hierarchy=False,
                    smiles="CCO",
                    export=False,
                )
            self.assertEqual([r["class_id"] for r in res_null], ["alcohol"])

            # input_smiles TSV path with smiles=None
            smiles_tsv = tmp / "mols.tsv"
            smiles_tsv.write_text("smiles\nCCO\n", encoding="utf-8")
            res_file = search_classes(
                classes_file=str(classes_tsv),
                closest_only=False,
                include_hierarchy=False,
                input_smiles=str(smiles_tsv),
                smiles=None,
                export=False,
            )
            self.assertIn("alcohol", {r["class_id"] for r in res_file})

            # include_hierarchy=True uses load_pkg_chemical_hierarchy
            with patch(
                "smartclass.chem.classification.search_classes.load_pkg_chemical_hierarchy",
                return_value={"root": ["alcohol"]},
            ) as mock_hier:
                res_hier = search_classes(
                    classes_file=str(classes_tsv),
                    closest_only=False,
                    include_hierarchy=True,
                    smiles="CCO",
                    export=False,
                )
                mock_hier.assert_called_once()
            self.assertIn("alcohol", {r["class_id"] for r in res_hier})

            # ChEMBL fallback: empty raises ValueError, populated classifies
            with (
                patch(
                    "smartclass.chem.classification.search_classes.load_latest_chembl",
                    return_value=rdSubstructLibrary.SubstructLibrary(),
                ),
                self.assertRaises(ValueError),
            ):
                search_classes(classes_file=str(classes_tsv), export=False)

            lib = rdSubstructLibrary.SubstructLibrary()
            ethanol = convert_smiles_to_mol("CCO")
            assert ethanol is not None
            lib.AddMol(ethanol)
            with patch(
                "smartclass.chem.classification.search_classes.load_latest_chembl",
                return_value=lib,
            ):
                res_chembl = search_classes(
                    classes_file=str(classes_tsv),
                    closest_only=False,
                    include_hierarchy=False,
                    export=False,
                )
            self.assertIn("alcohol", {r["class_id"] for r in res_chembl})


class TestClassificationMutationHardening(unittest.TestCase):
    """Kill mutation survivors in BFS ordering, FilterCatalog, and search_classes."""

    def test_bfs_order_differs_from_dict_order_and_handles_cycles(self) -> None:
        """Phase 1 traverses breadth-first from roots even when dict order is reversed."""
        from rdkit.Chem import SubstructMatchParameters

        from smartclass.chem.classification.bfs_search_classes_generator import (
            bfs_search_classes_generator,
            tqdm_bfs_search_classes_generator,
        )
        from smartclass.chem.conversion.convert_smiles_to_mol import (
            convert_smiles_to_mol,
        )

        ethanol = convert_smiles_to_mol("CCO")
        assert ethanol is not None
        classes = [
            {
                "c": ["[OX2H]"],
                "b": ["[OX2H]"],
                "a": ["[OX2H]"],
                "root": ["[OX2H]"],
            },
        ]
        hierarchy = {"root": ["a", "b"], "a": ["c"]}
        results = list(
            bfs_search_classes_generator(
                classes=classes,
                structures=[ethanol],
                params=SubstructMatchParameters(),
                class_hierarchy=hierarchy,
            ),
        )
        self.assertEqual([r["class_id"] for r in results], ["root", "a", "b", "c"])

        # Pure cycle + root component: root enqueued before cycle nodes, BFS child appended after
        cyc_classes = [
            {"y": ["[OX2H]"], "x": ["[OX2H]"], "w": ["[OX2H]"], "z": ["[OX2H]"]},
        ]
        cyc_hierarchy = {"x": ["y"], "y": ["x"], "z": ["w"]}
        cyc_results = list(
            tqdm_bfs_search_classes_generator(
                classes=cyc_classes,
                structures=[ethanol],
                params=SubstructMatchParameters(),
                class_hierarchy=cyc_hierarchy,
            ),
        )
        self.assertEqual([r["class_id"] for r in cyc_results], ["z", "x", "y", "w"])

        # Phase 2 must continue past already-searched hierarchy class to reach standalone class
        p2_classes = [{"root": ["[OX2H]"], "standalone": ["[OX2H]"]}]
        p2_results = list(
            bfs_search_classes_generator(
                classes=p2_classes,
                structures=[ethanol],
                params=SubstructMatchParameters(),
                class_hierarchy={"root": []},
            ),
        )
        self.assertEqual([r["class_id"] for r in p2_results], ["root", "standalone"])

        # Phase 1 forwards SubstructMatchParameters (useChirality=True matches only matching enantiomer)
        enantiomer_r = convert_smiles_to_mol("C[C@H](O)F")
        enantiomer_s = convert_smiles_to_mol("C[C@@H](O)F")
        assert enantiomer_r is not None and enantiomer_s is not None
        chiral_params = SubstructMatchParameters()
        chiral_params.useChirality = True
        chiral_results = list(
            bfs_search_classes_generator(
                classes=[{"chiral": ["C[C@H](O)F"]}],
                structures=[enantiomer_r, enantiomer_s],
                params=chiral_params,
                class_hierarchy={"chiral": []},
            ),
        )
        self.assertEqual(len(chiral_results), 1)

    def test_filter_catalog_flags_ties_and_cache_fields(self) -> None:
        """Verify _can_use_filter_catalog, tied pattern_ab, and cached result keys."""
        from unittest.mock import patch

        from rdkit.Chem import SubstructMatchParameters

        from smartclass.chem.classification.search_class import (
            _can_use_filter_catalog,
            search_class,
        )
        from smartclass.chem.conversion.convert_smiles_to_mol import (
            convert_smiles_to_mol,
        )

        p_default = SubstructMatchParameters()
        self.assertTrue(_can_use_filter_catalog(None))
        self.assertTrue(_can_use_filter_catalog(p_default))

        p_gen = SubstructMatchParameters()
        p_gen.useGenericMatchers = True
        self.assertFalse(_can_use_filter_catalog(p_gen))

        p_chiral = SubstructMatchParameters()
        p_chiral.useChirality = True
        self.assertFalse(_can_use_filter_catalog(p_chiral))

        ethanol = convert_smiles_to_mol("CCO")
        assert ethanol is not None
        # Tie: both [OX2H] and [CX4] have ab=1; first matching pattern wins
        tie_res = search_class({"tie": ["[OX2H]", "[CX4]"]}, [ethanol])
        self.assertEqual(len(tie_res), 1)
        self.assertEqual(tie_res[0]["class_structure"], "[OX2H]")

        # Shared cache preserves all exact keys across classes
        cache: dict[int, dict[str, str | int]] = {}
        r1 = search_class({"c1": ["[OX2H]"]}, [ethanol], structure_cache=cache)
        r2 = search_class({"c2": ["[CX4]"]}, [ethanol], structure_cache=cache)
        self.assertEqual(r1[0]["structure_smarts"], r2[0]["structure_smarts"])
        self.assertEqual(r1[0]["structure_ab"], r2[0]["structure_ab"])
        self.assertEqual(r1[0]["structure_inchikey"], r2[0]["structure_inchikey"])

        # Fallback to "" when inchikey/smarts converters return None
        with (
            patch(
                "smartclass.chem.classification.search_class.convert_mol_to_inchikey",
                return_value=None,
            ),
            patch(
                "smartclass.chem.classification.search_class.convert_mol_to_smarts",
                return_value=None,
            ),
        ):
            r_empty = search_class({"c3": ["[OX2H]"]}, [ethanol])
        self.assertEqual(r_empty[0]["structure_inchikey"], "")
        self.assertEqual(r_empty[0]["structure_smarts"], "")

    def test_search_classes_helpers_sorting_and_defaults(self) -> None:
        """Verify _load_classes null key, _filter_closest_matches fallback, export order, and classify_mols."""
        from typing import Any, cast

        import polars

        from smartclass.chem.classification.search_classes import (
            _filter_closest_matches,
            _parse_smiles_to_mols,
            classify_mols,
            export_classification_results,
            search_classes,
        )
        from smartclass.chem.conversion.convert_smiles_to_mol import (
            convert_smiles_to_mol,
        )

        # _parse_smiles_to_mols skips non-str and lowercase/uppercase/mixed-case "smiles"
        parsed = _parse_smiles_to_mols(
            cast(Any, [123, "smiles", "SMILES", "Smiles", "CCO"]),
        )
        self.assertEqual(len(parsed), 1)

        # _filter_closest_matches falls back to structure_smarts and keeps ties
        filtered = _filter_closest_matches([
            {
                "class_id": "a",
                "structure_inchikey": "",
                "structure_smarts": "C",
                "matched_ab": 3,
            },
            {
                "class_id": "b",
                "structure_inchikey": "",
                "structure_smarts": "C",
                "matched_ab": 3,
            },
            {
                "class_id": "c",
                "structure_inchikey": "",
                "structure_smarts": "C",
                "matched_ab": 1,
            },
            {
                "class_id": "d",
                "structure_inchikey": "",
                "structure_smarts": "",
                "matched_ab": 2,
            },
        ])
        self.assertEqual([r["class_id"] for r in filtered], ["a", "b", "d"])

        # classify_mols closest_only=False returns all matches
        acetic = convert_smiles_to_mol("CC(=O)O")
        assert acetic is not None
        all_matches = classify_mols(
            [acetic],
            [{"broad": ["[OX2H]"], "spec": ["[CX3](=O)[OX2H1]"]}],
            closest_only=False,
        )
        self.assertEqual({r["class_id"] for r in all_matches}, {"broad", "spec"})
        closest_matches = classify_mols(
            [acetic],
            [{"broad": ["[OX2H]"], "spec": ["[CX3](=O)[OX2H1]"]}],
        )
        self.assertEqual([r["class_id"] for r in closest_matches], ["spec"])

        # export_classification_results sorts by_class descending and by_structure ascending
        # (Z-KEY has higher matched_ab so by_structure must actively re-sort A-KEY ahead of Z-KEY)
        with tempfile.TemporaryDirectory() as tmpdir:
            nested = Path(tmpdir) / "deep" / "out"
            rows = [
                {"class_id": "high", "matched_ab": 9, "structure_inchikey": "Z-KEY"},
                {"class_id": "low", "matched_ab": 1, "structure_inchikey": "A-KEY"},
            ]
            export_classification_results(rows, output_dir=nested, prefix="custom")
            export_classification_results(rows, output_dir=nested, prefix="custom")
            by_cls = polars.read_csv(nested / "custom_by_class.tsv", separator="\t")
            by_str = polars.read_csv(nested / "custom_by_structure.tsv", separator="\t")
            self.assertEqual(by_cls["matched_ab"].to_list(), [9, 1])
            self.assertEqual(by_str["structure_inchikey"].to_list(), ["A-KEY", "Z-KEY"])

            # Empty classes_name_id/smarts default to "class"/"structure"
            cls_tsv = Path(tmpdir) / "cls.tsv"
            cls_tsv.write_text(
                "class\tstructure\nalcohol\t[CX4][OX2H]\n",
                encoding="utf-8",
            )
            res_def = search_classes(
                classes_file=str(cls_tsv),
                classes_name_id="",
                classes_name_smarts="",
                smiles="CCO",
                export=False,
            )
            self.assertEqual([r["class_id"] for r in res_def], ["alcohol"])

            # Rows where either class_id or class_smarts is None are skipped
            from unittest.mock import patch

            with patch(
                "smartclass.chem.classification.search_classes.load_pkg_classes",
                return_value=polars.DataFrame({
                    "class_id": [None, "no_smarts", "alcohol"],
                    "class_smarts": ["[OX2H]", None, "[CX4][OX2H]"],
                }),
            ):
                res_nk = search_classes(smiles="CCO", export=False)
            self.assertEqual([r["class_id"] for r in res_nk], ["alcohol"])

            # Default export=True writes to Config.output_dir
            from smartclass.config import Config, reset_config

            out_cfg = Path(tmpdir) / "cfg_out"
            with patch(
                "smartclass.chem.classification.search_classes.get_config",
                return_value=Config(output_dir=out_cfg),
            ):
                search_classes(classes_file=str(cls_tsv), smiles="CCO")
            self.assertTrue((out_cfg / "results_by_class.tsv").is_file())
            self.assertTrue((out_cfg / "results_by_structure.tsv").is_file())
            reset_config()

            # output_suffix normalization (bare word, leading _, leading -, blank, invalid separator)
            from smartclass.chem.classification.search_classes import (
                _normalize_output_suffix,
            )
            from smartclass.exceptions import InvalidInputError

            self.assertEqual(_normalize_output_suffix(None), "")
            self.assertEqual(_normalize_output_suffix(""), "")
            self.assertEqual(_normalize_output_suffix("   "), "")
            self.assertEqual(_normalize_output_suffix("v2"), "_v2")
            self.assertEqual(_normalize_output_suffix("_v2"), "_v2")
            self.assertEqual(_normalize_output_suffix("-v2"), "-v2")
            with self.assertRaises(InvalidInputError):
                _normalize_output_suffix("bad/suffix")
            with self.assertRaises(InvalidInputError):
                _normalize_output_suffix("bad\\suffix")

            suff_dir = Path(tmpdir) / "suff_out"
            search_classes(
                classes_file=str(cls_tsv),
                smiles="CCO",
                output_dir=suff_dir,
                output_suffix="batch1",
            )
            self.assertTrue((suff_dir / "results_by_class_batch1.tsv").is_file())
            self.assertTrue((suff_dir / "results_by_structure_batch1.tsv").is_file())

            export_classification_results(
                rows,
                output_dir=suff_dir,
                prefix="custom",
                suffix="-run2",
            )
            self.assertTrue((suff_dir / "custom_by_class-run2.tsv").is_file())
            self.assertTrue((suff_dir / "custom_by_structure-run2.tsv").is_file())


class TestMatchSemantics(unittest.TestCase):
    """Test that matches are chemically correct and attributed to the right molecule."""

    @staticmethod
    def _matches(pattern: str, *smiles: str) -> list[bool]:
        """Return whether each SMILES belongs to the class defined by ``pattern``."""
        return [
            bool(classify_mols([Chem.MolFromSmiles(smi)], [{"class": [pattern]}]))
            for smi in smiles
        ]

    def test_substruct_library_hits_keep_their_own_identifiers(self) -> None:
        """Library hits report the InChIKey of the molecule that matched."""
        holder = rdSubstructLibrary.CachedTrustedSmilesMolHolder()
        smiles = ["CCO", "CCCO", "CCN", "Oc1ccccc1", "CC(=O)O", "CCCCO"]
        for smi in smiles:
            holder.AddSmiles(smi)
        results = classify_mols(
            rdSubstructLibrary.SubstructLibrary(holder),
            [{"hydroxyl": ["[OX2H]"], "any": ["*"]}],
            closest_only=False,
        )
        keys = {smi: Chem.MolToInchiKey(Chem.MolFromSmiles(smi)) for smi in smiles}
        self.assertEqual(
            [r["structure_inchikey"] for r in results if r["class_id"] == "any"],
            list(keys.values()),
        )
        self.assertEqual(
            [r["structure_inchikey"] for r in results if r["class_id"] == "hydroxyl"],
            [key for smi, key in keys.items() if smi != "CCN"],
        )

    def test_kekule_smiles_class_matches_aromatic_structures(self) -> None:
        """Kekule and aromatic spellings of a class are equivalent, wildcards included."""
        for pattern in ("*C1=CC=CC=C1", "*c1ccccc1"):
            self.assertEqual(
                self._matches(pattern, "Cc1ccccc1", "CC1CCCCC1"),
                [True, False],
            )
        camptothecin = "CC[C@@]1(O)C(=O)OCC2=C1C=C1N(CC3=CC4=CC=CC=C4N=C13)C2=O"
        pattern = dict(load_pkg_mia().iter_rows())["Camptothecin"]
        self.assertEqual(self._matches(pattern, camptothecin), [True])

    def test_stereospecific_class_requires_its_configuration(self) -> None:
        """A stereospecific class rejects the enantiomer and undefined stereochemistry."""
        self.assertEqual(
            self._matches(
                "C[C@H](N)C(=O)O",
                "C[C@H](N)C(=O)O",
                "C[C@@H](N)C(=O)O",
                "CC(N)C(=O)O",
            ),
            [True, False, False],
        )

    def test_hydrogen_queries_match_implicit_hydrogens(self) -> None:
        """Ajmalicine (free indole N-H) belongs to the bundled Ajmalicine class."""
        ajmalicine = "C[C@@H]1OC=C([C@@H]2C[C@H]3c4[nH]c5ccccc5c4CCN3C[C@H]12)C(=O)OC"
        pattern = dict(load_pkg_mia().iter_rows())["Ajmalicine"]
        self.assertEqual(
            self._matches(pattern, ajmalicine, "c1ccc2[nH]ccc2c1"),
            [True, False],
        )
        mol = Chem.MolFromSmiles(ajmalicine)
        self.assertEqual(len(search_class({"Ajmalicine": [pattern]}, [mol])), 1)

    def test_closest_match_is_kept_for_each_tautomer(self) -> None:
        """Tautomers sharing a standard InChIKey are ranked independently."""
        results = classify_mols(
            [Chem.MolFromSmiles("CC(=O)NC"), Chem.MolFromSmiles("CC(O)=NC")],
            [{"amide": ["CC(=O)NC"], "iminol": ["OC=N"]}],
        )
        self.assertEqual([r["class_id"] for r in results], ["amide", "iminol"])

    def test_unparsable_smiles_are_reported(self) -> None:
        """Dropped input structures are counted in a warning."""
        with self.assertLogs("smartclass", level="WARNING") as logs:
            _parse_smiles_to_mols(["CCO", "not_a_smiles", "C1CC"])
        self.assertIn("2 of 3", logs.output[0])

    def test_check_classification_flags_incomplete_mcs(self) -> None:
        """An MCS search stopped by the timeout is marked as such."""
        with tempfile.TemporaryDirectory() as tmpdir:
            tsv = Path(tmpdir) / "mols.tsv"
            tsv.write_text("ParentName\tsmiles\nA\tCCO\nA\tCCCO\n", encoding="utf-8")
            with patch(
                "smartclass.chem.classification.check_classification.calculate_mcs",
                return_value=SimpleNamespace(
                    smartsString="[#6]",
                    numAtoms=1,
                    numBonds=0,
                    canceled=True,
                ),
            ):
                results = check_classification(classes=("A",), classified_mols=tsv)
        self.assertIs(results[0]["timed_out"], True)
