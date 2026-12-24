"""Tests for molecular mass conversion and Wikidata transforms."""

from __future__ import annotations

import unittest

from smartclass.chem.conversion.convert_inchi_to_mass import convert_inchi_to_mass
from smartclass.chem.conversion.convert_mol_to_mass import (
    convert_mol_to_mass,
    format_mass,
)
from smartclass.chem.conversion.convert_smiles_to_mass import convert_smiles_to_mass
from smartclass.chem.conversion.convert_smiles_to_mol import convert_smiles_to_mol
from smartclass.resources.wikidata.transforms import (
    check_smiles,
    transform_formula_to_formula,
    transform_inchi_mass_to_inchi_mass,
    transform_inchi_to_average_mass,
    transform_inchi_to_mass,
    transform_inchi_to_smiles_canonical,
    transform_inchi_to_smiles_isomeric,
    transform_smiles_c_to_smiles_c_tauto,
    transform_smiles_i_to_smiles_c,
    transform_smiles_i_to_smiles_i,
    transform_smiles_i_to_smiles_i_tauto,
    transform_smiles_mass_to_smiles_mass,
    transform_smiles_to_average_mass,
    transform_smiles_to_formula,
    transform_smiles_to_inchi,
    transform_smiles_to_mass,
)

# Representative Wikidata structures from User_talk:AdrianoRutz#Molecular_masses
HEXABROMOETHANE_SMILES = "BrC(Br)(Br)C(Br)(Br)Br"
HEXABROMOETHANE_INCHI = "InChI=1S/C2Br6/c3-1(4,5)2(6,7)8"
LUMISTEROL3_SMILES = (
    "CC(C)CCC[C@@H](C)[C@H]1CC[C@H]2C3=CC=C4C[C@@H](O)CC[C@]4(C)[C@H]3CC[C@]12C"
)
LUMISTEROL3_INCHI = (
    "InChI=1S/C27H44O/c1-18(2)7-6-8-19(3)23-11-12-24-22-10-9-20-17-21(28)"
    "13-15-26(20,4)25(22)14-16-27(23,24)5/h9-10,18-19,21,23-25,28H,6-8,11-17H2,"
    "1-5H3/t19-,21+,23-,24+,25+,26+,27-/m1/s1"
)
WATER_SMILES = "O"
WATER_INCHI = "InChI=1S/H2O/h1H2"


class TestMolecularMassConversion(unittest.TestCase):
    """Test monoisotopic exact mass, average molecular weight, and formatting."""

    def test_format_mass_rounding_and_trailing_zeros(self) -> None:
        """format_mass rounds cleanly without IEEE-754 noise or trailing zeros."""
        self.assertEqual(format_mass(497.51002260000007, 6), "497.510023")
        self.assertEqual(format_mass(384.33921602799995, 6), "384.339216")
        self.assertEqual(format_mass(18.010564684, 6), "18.010565")
        self.assertEqual(format_mass(18.015, 3), "18.015")
        self.assertEqual(format_mass(503.44599999999997, 3), "503.446")
        self.assertEqual(format_mass(12.0000001, 6), "12")
        self.assertEqual(format_mass(0.0, 6), "0")
        with self.assertRaises(ValueError):
            format_mass(18.0, -1)

    def test_exact_and_average_masses(self) -> None:
        """Exact mass defaults to 6 decimals; average mass defaults to 3 decimals."""
        hexabromo_mol = convert_smiles_to_mol(HEXABROMOETHANE_SMILES)
        assert hexabromo_mol is not None
        self.assertEqual(convert_mol_to_mass(hexabromo_mol), 497.510023)
        self.assertEqual(convert_mol_to_mass(hexabromo_mol, exact=False), 503.446)
        self.assertEqual(
            convert_smiles_to_mass(HEXABROMOETHANE_SMILES),
            497.510023,
        )
        self.assertEqual(
            convert_smiles_to_mass(HEXABROMOETHANE_SMILES, exact=False),
            503.446,
        )
        self.assertEqual(
            convert_inchi_to_mass(HEXABROMOETHANE_INCHI),
            497.510023,
        )
        self.assertEqual(
            convert_inchi_to_mass(HEXABROMOETHANE_INCHI, exact=False),
            503.446,
        )

        # Lumisterol 3 example (exact structure mass matches Wikidata Q106039637)
        lumisterol_mol = convert_smiles_to_mol(
            "CC(C)CCC[C@@H](C)[C@H]1CC[C@H]2C(=CC=C3C[C@@H](O)CC[C@@]32C)C1",
        )
        assert lumisterol_mol is not None
        self.assertEqual(
            convert_smiles_to_mass(
                "CC(C)CCC[C@@H](C)[C@H]1CC[C@H]2/C(=C/C=C3\\C[C@@H](O)CC[C@@]3(C)[C@H]2CC1)C",
            ),
            convert_mol_to_mass(
                convert_smiles_to_mol(
                    "CC(C)CCC[C@@H](C)[C@H]1CC[C@H]2/C(=C/C=C3\\C[C@@H](O)CC[C@@]3(C)[C@H]2CC1)C",
                ),
            ),
        )
        # Actual Q106039637 formula C27H44O exact mass
        c27h44o_mol = convert_smiles_to_mol(
            "CC(C)CCC[C@@H](C)[C@H]1CC[C@H]2C3=CC=C4C[C@@H](O)CC[C@]4(C)[C@H]3CC[C@]12C",
        )
        assert c27h44o_mol is not None
        self.assertEqual(convert_mol_to_mass(c27h44o_mol), 384.339216)

        # Water
        self.assertEqual(convert_smiles_to_mass(WATER_SMILES), 18.010565)
        self.assertEqual(convert_smiles_to_mass(WATER_SMILES, exact=False), 18.015)
        self.assertEqual(convert_inchi_to_mass(WATER_INCHI), 18.010565)
        self.assertEqual(convert_inchi_to_mass(WATER_INCHI, exact=False), 18.015)

        # Custom decimals
        self.assertEqual(convert_smiles_to_mass(WATER_SMILES, decimals=4), 18.0106)
        self.assertEqual(
            convert_smiles_to_mass(WATER_SMILES, exact=False, decimals=2),
            18.02,
        )

    def test_invalid_and_dummy_inputs(self) -> None:
        """None, empty, invalid, and negative-decimal inputs behave safely."""
        self.assertIsNone(convert_mol_to_mass(None))
        self.assertIsNone(convert_smiles_to_mass(""))
        self.assertIsNone(convert_smiles_to_mass("NOT_A_SMILES@@@"))
        self.assertIsNone(convert_inchi_to_mass(""))
        self.assertIsNone(convert_inchi_to_mass("InChI=invalid"))

        # Dummy atom '*' has no defined mass
        dummy_mol = convert_smiles_to_mol("*")
        assert dummy_mol is not None
        self.assertIsNone(convert_mol_to_mass(dummy_mol))
        self.assertIsNone(
            transform_smiles_to_mass(
                {"structure": "http://www.wikidata.org/entity/Q1", "smiles": "*"},
            ),
        )

        with self.assertRaises(ValueError):
            convert_smiles_to_mass("CCO", decimals=-2)


class TestWikidataMassTransforms(unittest.TestCase):
    """Test P2067 add and replace Wikidata transforms."""

    def test_add_mass_column_order_and_qualifiers(self) -> None:
        """Exact mass emits qal1013 immediately after P2067; average omits qal1013."""
        exact_row = transform_smiles_to_mass({
            "structure": "http://www.wikidata.org/entity/Q83082221",
            "smiles": HEXABROMOETHANE_SMILES,
        })
        self.assertEqual(
            exact_row,
            {
                "qid": "Q83082221",
                "P2067": "+497.510023U483261",
                "qal1013": "Q3297559",
                "S887": "Q113907573",
                "s233": f'"{HEXABROMOETHANE_SMILES}"',
            },
        )
        assert exact_row is not None
        self.assertEqual(
            list(exact_row.keys()),
            ["qid", "P2067", "qal1013", "S887", "s233"],
        )

        iso_row = transform_smiles_to_mass({
            "structure": "http://www.wikidata.org/entity/Q83082221",
            "smiles_isomeric": HEXABROMOETHANE_SMILES,
        })
        assert iso_row is not None
        self.assertEqual(iso_row["S887"], "Q123282952")
        self.assertEqual(iso_row["s2017"], f'"{HEXABROMOETHANE_SMILES}"')

        avg_row = transform_smiles_to_average_mass({
            "structure": "http://www.wikidata.org/entity/Q83082221",
            "smiles": HEXABROMOETHANE_SMILES,
        })
        self.assertEqual(
            avg_row,
            {
                "qid": "Q83082221",
                "P2067": "+503.446U483261",
                "S887": "Q113907573",
                "s233": f'"{HEXABROMOETHANE_SMILES}"',
            },
        )
        assert avg_row is not None
        self.assertNotIn("qal1013", avg_row)

        inchi_exact = transform_inchi_to_mass({
            "structure": "http://www.wikidata.org/entity/Q83082221",
            "inchi": HEXABROMOETHANE_INCHI,
        })
        self.assertEqual(
            inchi_exact,
            {
                "qid": "Q83082221",
                "P2067": "+497.510023U483261",
                "qal1013": "Q3297559",
                "S887": "Q123137214",
                "s234": f'"{HEXABROMOETHANE_INCHI}"',
            },
        )
        assert inchi_exact is not None
        self.assertEqual(
            list(inchi_exact.keys()),
            ["qid", "P2067", "qal1013", "S887", "s234"],
        )

        inchi_avg = transform_inchi_to_average_mass({
            "structure": "http://www.wikidata.org/entity/Q83082221",
            "inchi": HEXABROMOETHANE_INCHI,
        })
        self.assertEqual(
            inchi_avg,
            {
                "qid": "Q83082221",
                "P2067": "+503.446U483261",
                "S887": "Q123137214",
                "s234": f'"{HEXABROMOETHANE_INCHI}"',
            },
        )

    def test_replace_mass_cleans_overprecision_and_preserves_literal(self) -> None:
        """Overprecise IEEE-754 floats are replaced preserving exact -P2067 literal."""
        res_hex = transform_smiles_mass_to_smiles_mass({
            "structure": "http://www.wikidata.org/entity/Q83082221",
            "smiles": HEXABROMOETHANE_SMILES,
            "mass": "+497.51002260000007",
            "unit": "http://www.wikidata.org/entity/Q483261",
        })
        self.assertEqual(
            res_hex,
            {
                "qid": "Q83082221",
                "-P2067": "+497.51002260000007U483261",
                "P2067": "+497.510023U483261",
                "qal1013": "Q3297559",
                "S887": "Q123282952",
                "s2017": f'"{HEXABROMOETHANE_SMILES}"',
            },
        )

        res_lum = transform_inchi_mass_to_inchi_mass({
            "structure": "http://www.wikidata.org/entity/Q106039637",
            "inchi": LUMISTEROL3_INCHI,
            "mass": "+384.33921602799995",
            "unit": "http://www.wikidata.org/entity/Q483261",
        })
        self.assertEqual(
            res_lum,
            {
                "qid": "Q106039637",
                "-P2067": "+384.33921602799995U483261",
                "P2067": "+384.339216U483261",
                "qal1013": "Q3297559",
                "S887": "Q123137214",
                "s234": f'"{LUMISTEROL3_INCHI}"',
            },
        )

        # Bounds formatting
        res_bounds = transform_smiles_mass_to_smiles_mass({
            "structure": "Q83082221",
            "smiles": HEXABROMOETHANE_SMILES,
            "mass": "400.0",
            "lower": "399.9",
            "upper": "400.1",
            "unit": "Q483261",
        })
        assert res_bounds is not None
        self.assertEqual(res_bounds["-P2067"], "+400.0[399.9,400.1]U483261")
        self.assertEqual(res_bounds["P2067"], "+497.510023U483261")

        # Uncertainty (±) formatting
        res_err = transform_smiles_mass_to_smiles_mass({
            "structure": "Q83082221",
            "smiles": HEXABROMOETHANE_SMILES,
            "mass": "400.0±0.1",
            "unit": "Q483261",
        })
        assert res_err is not None
        self.assertEqual(res_err["-P2067"], "+400.0~0.1U483261")

    def test_replace_mass_protects_valid_average_non_dalton_and_criterion(self) -> None:
        """Valid average masses, non-Dalton units, and non-monoisotopic criteria are skipped."""
        # Valid average masses on hexabromoethane and water
        for mass_val in ("503.4", "503.446"):
            self.assertIsNone(
                transform_smiles_mass_to_smiles_mass({
                    "structure": "Q83082221",
                    "smiles": HEXABROMOETHANE_SMILES,
                    "mass": mass_val,
                }),
            )
            self.assertIsNone(
                transform_inchi_mass_to_inchi_mass({
                    "structure": "Q83082221",
                    "inchi": HEXABROMOETHANE_INCHI,
                    "mass": mass_val,
                }),
            )
        self.assertIsNone(
            transform_smiles_mass_to_smiles_mass({
                "structure": "Q283",
                "smiles": WATER_SMILES,
                "mass": "18.02",
            }),
        )

        # Non-Dalton unit (Q11570 = kilogram)
        self.assertIsNone(
            transform_smiles_mass_to_smiles_mass({
                "structure": "Q83082221",
                "smiles": HEXABROMOETHANE_SMILES,
                "mass": "400.0",
                "unit": "http://www.wikidata.org/entity/Q11570",
            }),
        )

        # Non-monoisotopic P1013 criterion
        self.assertIsNone(
            transform_smiles_mass_to_smiles_mass({
                "structure": "Q83082221",
                "smiles": HEXABROMOETHANE_SMILES,
                "mass": "400.0",
                "unit": "Q483261",
                "criterion": "http://www.wikidata.org/entity/Q100989",
            }),
        )

        # Wrong mass is replaced
        wrong_res = transform_smiles_mass_to_smiles_mass({
            "structure": "Q83082221",
            "smiles": HEXABROMOETHANE_SMILES,
            "mass": "400.0",
        })
        assert wrong_res is not None
        self.assertEqual(wrong_res["-P2067"], "+400.0U483261")
        self.assertEqual(wrong_res["P2067"], "+497.510023U483261")

        # Missing / empty / unparsable mass returns None
        for bad_mass in (None, "", "not-a-number", "±0.1"):
            self.assertIsNone(
                transform_smiles_mass_to_smiles_mass({
                    "structure": "Q83082221",
                    "smiles": HEXABROMOETHANE_SMILES,
                    "mass": bad_mass,
                }),
            )


class TestOtherWikidataTransforms(unittest.TestCase):
    """Test non-mass Wikidata transform functions."""

    def test_inchi_to_smiles_canonical_and_isomeric(self) -> None:
        """Canonical drops stereo/isotopes; isomeric requires stereo/isotope markers."""
        # Ethanol (non-isomeric)
        self.assertEqual(
            transform_inchi_to_smiles_canonical({
                "structure": "http://www.wikidata.org/entity/Q153",
                "inchi": "InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3",
            }),
            {
                "qid": "Q153",
                "P233": '"CCO"',
                "S887": "Q123137214",
                "s234": '"InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3"',
            },
        )
        self.assertIsNone(
            transform_inchi_to_smiles_isomeric({
                "structure": "http://www.wikidata.org/entity/Q153",
                "inchi": "InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3",
            }),
        )

        # L-alanine (isomeric)
        l_ala_inchi = "InChI=1S/C3H7NO2/c1-2(4)3(5)6/h2H,4H2,1H3,(H,5,6)/t2-/m0/s1"
        self.assertIsNone(
            transform_inchi_to_smiles_canonical({
                "structure": "Q218642",
                "inchi": l_ala_inchi,
            }),
        )
        iso_row = transform_inchi_to_smiles_isomeric({
            "structure": "http://www.wikidata.org/entity/Q218642",
            "inchi": l_ala_inchi,
        })
        assert iso_row is not None
        self.assertEqual(iso_row["qid"], "Q218642")
        self.assertEqual(iso_row["S887"], "Q123137214")
        self.assertEqual(iso_row["s234"], f'"{l_ala_inchi}"')
        self.assertIn("@", iso_row["P2017"])

    def test_tautomer_and_isomeric_smiles_transforms(self) -> None:
        """Tautomer and isomeric flagging transforms work cleanly."""
        self.assertEqual(
            transform_smiles_c_to_smiles_c_tauto({
                "structure": "http://www.wikidata.org/entity/Q1",
                "smiles_canonical": "OC=N",
            }),
            {"qid": "Q1", "-P233": '"OC=N"', "P233": '"NC=O"'},
        )
        self.assertIsNone(
            transform_smiles_c_to_smiles_c_tauto({
                "structure": "Q1",
                "smiles_canonical": "CCO",
            }),
        )
        self.assertEqual(
            transform_smiles_i_to_smiles_i_tauto({
                "structure": "http://www.wikidata.org/entity/Q2",
                "smiles_isomeric": "OC=N",
            }),
            {"qid": "Q2", "-P2017": '"OC=N"', "P2017": '"NC=O"'},
        )
        self.assertEqual(
            transform_smiles_i_to_smiles_i({
                "structure": "http://www.wikidata.org/entity/Q3",
                "smiles_isomeric": "CCO",
            }),
            {"qid": "Q3", "-P2017": '"CCO"'},
        )
        self.assertIsNone(
            transform_smiles_i_to_smiles_i({
                "structure": "Q3",
                "smiles_isomeric": r"C\C=C\C",
            }),
        )
        self.assertEqual(
            transform_smiles_i_to_smiles_c({
                "structure": "http://www.wikidata.org/entity/Q4",
                "smiles_isomeric": "N[C@@H](C)C(=O)O",
            }),
            {
                "qid": "Q4",
                "P233": '"CC(N)C(=O)O"',
                "S887": "Q123282952",
                "s2017": '"N[C@@H](C)C(=O)O"',
            },
        )

    def test_formula_inchi_and_check_smiles_transforms(self) -> None:
        """Formula, InChI, and check_smiles transforms emit expected records."""
        self.assertEqual(
            transform_smiles_to_formula({
                "structure": "http://www.wikidata.org/entity/Q153",
                "smiles": "CCO",
            }),
            {
                "qid": "Q153",
                "P274": '"C₂H₆O"',
                "S887": "Q113907573",
                "s233": '"CCO"',
            },
        )
        self.assertEqual(
            transform_formula_to_formula({
                "structure": "http://www.wikidata.org/entity/Q153",
                "smiles_isomeric": "CCO",
                "formula": "C2H6O",
            }),
            {
                "qid": "Q153",
                "-P274": '"C2H6O"',
                "P274": '"C₂H₆O"',
                "S887": "Q123282952",
                "s2017": '"CCO"',
            },
        )
        self.assertEqual(
            transform_smiles_to_inchi({
                "structure": "http://www.wikidata.org/entity/Q153",
                "smiles": "CCO",
            }),
            {
                "qid": "Q153",
                "P234": '"InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3"',
                "S887": "Q113907573",
                "s233": '"CCO"',
            },
        )
        self.assertEqual(
            transform_smiles_to_inchi({
                "structure": "Q153",
                "smiles": "CCO",
                "inchi": "InChI=1S/WRONG",
            }),
            {
                "qid": "Q153",
                "P234": '"InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3"',
                "S887": "Q113907573",
                "s233": '"CCO"',
                "-P234": '"InChI=1S/WRONG"',
            },
        )
        self.assertIsNone(
            check_smiles({"structure": "Q153", "smiles": "CCO"}),
        )
        self.assertEqual(
            check_smiles({
                "structure": "http://www.wikidata.org/entity/Q999",
                "smiles": "INVALID@@@",
            }),
            {"qid": "Q999", "smiles": '"INVALID@@@"'},
        )


class TestMassHelpersAndRemainingTransforms(unittest.TestCase):
    """Test remaining _mass helpers, stereoisomer/InChIKey transforms, and None paths."""

    def test_mass_helpers_and_replace_edge_cases(self) -> None:
        """Cover scientific notation, integer decimals, non-QID unit, dummy, missing QID, unchanged, exact=False."""
        from smartclass.resources.wikidata.transforms._mass import (
            count_decimal_places,
            parse_wikidata_mass,
        )

        self.assertEqual(count_decimal_places("1.25e2"), 2)
        self.assertEqual(count_decimal_places("5E-3"), 0)
        self.assertEqual(count_decimal_places("18"), 0)

        self.assertEqual(
            parse_wikidata_mass({"mass": "18.0", "unit": "dalton"}),
            ("18.0", 18.0, "dalton", "+18.0U483261"),
        )
        self.assertIsNone(
            transform_smiles_mass_to_smiles_mass({
                "structure": "Q1",
                "smiles": "*",
                "mass": "10.0",
            }),
        )
        self.assertIsNone(
            transform_smiles_mass_to_smiles_mass({
                "smiles": WATER_SMILES,
                "mass": "99.0",
            }),
        )
        self.assertIsNone(
            transform_smiles_mass_to_smiles_mass({
                "structure": "Q283",
                "smiles": WATER_SMILES,
                "mass": "18.010565",
            }),
        )
        avg_replace = transform_smiles_mass_to_smiles_mass(
            {
                "structure": "Q283",
                "smiles": WATER_SMILES,
                "mass": "99.0",
            },
            exact=False,
        )
        self.assertEqual(
            avg_replace,
            {
                "qid": "Q283",
                "-P2067": "+99.0U483261",
                "P2067": "+18.015U483261",
                "S887": "Q123282952",
                "s2017": f'"{WATER_SMILES}"',
            },
        )
        assert avg_replace is not None
        self.assertNotIn("qal1013", avg_replace)

    def test_stereoisomer_and_inchikey_transforms(self) -> None:
        """Test entity/stereoisomer reclassification and InChI->InChIKey transforms."""
        from smartclass.resources.wikidata.transforms import (
            transform_entities_to_stereoisomers,
            transform_inchi_to_inchikey,
            transform_stereoisomers_to_entities,
        )

        self.assertEqual(
            transform_entities_to_stereoisomers({
                "structure": "http://www.wikidata.org/entity/Q1",
                "smiles": "NC(C)C(=O)O",
            }),
            {"qid": "Q1", "-P31": "Q113145171", "P31": "Q59199015"},
        )
        self.assertIsNone(
            transform_entities_to_stereoisomers({
                "structure": "Q1",
                "smiles": "N[C@@H](C)C(=O)O",
            }),
        )
        self.assertIsNone(
            transform_entities_to_stereoisomers({
                "structure": "Q1",
                "smiles": "INVALID@@@",
            }),
        )

        self.assertEqual(
            transform_stereoisomers_to_entities({
                "structure": "http://www.wikidata.org/entity/Q1",
                "smiles": "N[C@@H](C)C(=O)O",
            }),
            {"qid": "Q1", "P31": "Q113145171", "-P31": "Q59199015"},
        )
        self.assertIsNone(
            transform_stereoisomers_to_entities({
                "structure": "Q1",
                "smiles": "NC(C)C(=O)O",
            }),
        )
        self.assertIsNone(
            transform_stereoisomers_to_entities({
                "structure": "Q1",
                "smiles": "INVALID@@@",
            }),
        )

        self.assertEqual(
            transform_inchi_to_inchikey({
                "structure": "http://www.wikidata.org/entity/Q153",
                "inchi": "InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3",
            }),
            {
                "qid": "Q153",
                "P235": '"LFQSCWFLJHTTHZ-UHFFFAOYSA-N"',
                "S887": "Q123137214",
                "s234": '"InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3"',
            },
        )
        self.assertIsNone(
            transform_inchi_to_inchikey({"structure": "Q153", "inchi": "bad"}),
        )

    def test_remaining_none_and_unchanged_transform_paths(self) -> None:
        """All transforms return None on invalid, missing, or already-normalized inputs."""
        self.assertIsNone(
            transform_formula_to_formula({
                "structure": "Q153",
                "smiles": "CCO",
                "formula": "C₂H₆O",
            }),
        )
        self.assertIsNone(
            transform_inchi_mass_to_inchi_mass({
                "structure": "Q1",
                "inchi": "InChI=invalid",
                "mass": "18.0",
            }),
        )
        self.assertIsNone(
            transform_inchi_to_smiles_canonical({"structure": "Q1", "inchi": "bad"}),
        )
        self.assertIsNone(
            transform_inchi_to_smiles_isomeric({"structure": "Q1", "inchi": "bad"}),
        )
        self.assertIsNone(transform_smiles_c_to_smiles_c_tauto({"structure": "Q1"}))
        self.assertIsNone(
            transform_smiles_i_to_smiles_c({"structure": "Q1", "smiles_isomeric": ""}),
        )
        self.assertIsNone(transform_smiles_i_to_smiles_i_tauto({"structure": "Q1"}))
        self.assertIsNone(
            transform_smiles_i_to_smiles_i_tauto({
                "structure": "Q1",
                "smiles_isomeric": "N[C@@H](C)C(=O)O",
            }),
        )
        self.assertIsNone(
            transform_smiles_mass_to_smiles_mass({
                "structure": "Q1",
                "smiles": "INVALID@@@",
                "mass": "18.0",
            }),
        )
        self.assertIsNone(
            transform_smiles_to_formula({"structure": "Q1", "smiles": "INVALID@@@"}),
        )
        self.assertIsNone(
            transform_smiles_to_inchi({"structure": "Q1", "smiles": "INVALID@@@"}),
        )
        self.assertIsNone(
            transform_smiles_to_inchi({
                "structure": "Q153",
                "smiles": "CCO",
                "inchi": "InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3",
            }),
        )


class TestMassAndTransformsMutationHardening(unittest.TestCase):
    """Kill mutation survivors in _mass helpers, mass rounding, and transform fallbacks."""

    def test_mass_helpers_boundaries_and_non_str(self) -> None:
        """Test exact tolerances, unit QID parsing, bounds, and qualifier flags."""
        from typing import Any, cast

        from smartclass.resources.wikidata.transforms._mass import (
            build_add_mass_record,
            build_replace_mass_record,
            count_decimal_places,
            is_valid_average_mass,
            parse_wikidata_mass,
            strip_wikidata_prefix,
        )

        self.assertEqual(strip_wikidata_prefix(cast(Any, 123)), "")
        self.assertEqual(strip_wikidata_prefix(""), "")
        self.assertEqual(count_decimal_places("+1.25e-2"), 2)
        self.assertEqual(count_decimal_places("-12.345"), 3)

        self.assertIsNone(parse_wikidata_mass({"mass": 18.0}))
        self.assertEqual(
            parse_wikidata_mass({"mass": "-18.0", "unit": "Q483261"}),
            ("-18.0", -18.0, "Q483261", "-18.0U483261"),
        )
        self.assertEqual(
            parse_wikidata_mass({"mass": "18.0", "unit": "X123"}),
            ("18.0", 18.0, "X123", "+18.0U483261"),
        )
        self.assertEqual(
            parse_wikidata_mass({"mass": "18.0", "unit": "Q1"}),
            ("18.0", 18.0, "Q1", "+18.0U1"),
        )
        self.assertEqual(
            parse_wikidata_mass({"mass": "+18.0"}),
            ("18.0", 18.0, "Q483261", "+18.0U483261"),
        )
        self.assertEqual(
            parse_wikidata_mass({"mass": "18.0", "lower": "17.9"}),
            ("18.0", 18.0, "Q483261", "+18.0U483261"),
        )

        # is_valid_average_mass boundaries: exact tol and default avg_tol (wd_decimals=2 -> 0.015)
        self.assertTrue(is_valid_average_mass("18.0", 18.0, 18.25, 17.5, 0.25))
        self.assertTrue(is_valid_average_mass("18.01", 18.01, 18.024, 17.99, 0.001))
        self.assertFalse(is_valid_average_mass("18.01", 18.01, 18.026, 17.99, 0.001))
        self.assertFalse(is_valid_average_mass("18.0", 18.0, 18.125, 17.875, 0.25))

        # build_add_mass_record: empty qid/zero mass rejected; mass=0.5 allowed; exact=False default decimals
        self.assertIsNone(build_add_mass_record("", 18.0, "Q113907573"))
        self.assertIsNone(build_add_mass_record("Q1", 0.0, "Q113907573"))
        self.assertEqual(
            build_add_mass_record("Q283", 18.01528, "Q113907573", exact=False),
            {"qid": "Q283", "P2067": "+18.015U483261", "S887": "Q113907573"},
        )
        self.assertEqual(
            build_add_mass_record("Q1", 0.5, "Q113907573", include_qualifier=False),
            {"qid": "Q1", "P2067": "+0.5U483261", "S887": "Q113907573"},
        )
        self.assertEqual(
            build_add_mass_record("Q1", 18.010565, "Q113907573", decimals=4),
            {
                "qid": "Q1",
                "P2067": "+18.0106U483261",
                "qal1013": "Q3297559",
                "S887": "Q113907573",
            },
        )

        # build_replace_mass_record exact tolerance & decimal boundaries
        base = {"structure": "Q1", "mass": "18.0", "unit": "Q483261"}
        self.assertIsNone(
            build_replace_mass_record(base, 18.25, 19.0, "Q113907573", tol=0.25),
        )
        self.assertIsNotNone(
            build_replace_mass_record(base, 18.5, 19.0, "Q113907573", tol=0.25),
        )
        self.assertIsNone(
            build_replace_mass_record(
                {"structure": "Q1", "mass": "18.0106", "unit": "Q483261"},
                18.010565,
                18.015,
                "Q113907573",
                decimals=4,
            ),
        )
        self.assertEqual(
            build_replace_mass_record(
                {"structure": "Q1", "mass": "18.015", "unit": "Q483261"},
                18.010565,
                18.015,
                "Q113907573",
                protect_average_mass=False,
                include_qualifier=False,
            ),
            {
                "qid": "Q1",
                "-P2067": "+18.015U483261",
                "P2067": "+18.010565U483261",
                "S887": "Q113907573",
            },
        )
        self.assertIsNone(
            build_replace_mass_record(
                {"structure": "Q1", "mass": "497.51002260000007", "unit": "Q483261"},
                497.5100226,
                503.446,
                "Q113907573",
                fix_overprecision=False,
            ),
        )
        self.assertEqual(
            build_replace_mass_record(
                {"structure": "Q1", "mass": "0.1", "unit": "Q483261"},
                0.5,
                0.5,
                "Q113907573",
            ),
            {
                "qid": "Q1",
                "-P2067": "+0.1U483261",
                "P2067": "+0.5U483261",
                "qal1013": "Q3297559",
                "S887": "Q113907573",
            },
        )

    def test_transforms_decimals_fallbacks_stereo_and_inchi_limit(self) -> None:
        """Verify decimals/flag forwarding, canonical/isomeric fallbacks, stereo preservation, and 1500-char InChI cap."""
        from smartclass.chem.conversion.convert_inchi_to_mass import (
            convert_inchi_to_mass,
        )

        self.assertEqual(convert_inchi_to_mass(WATER_INCHI, decimals=4), 18.0106)
        self.assertEqual(
            transform_smiles_to_mass(
                {"structure": "Q283", "smiles_canonical": WATER_SMILES},
                decimals=4,
                include_qualifier=False,
            ),
            {
                "qid": "Q283",
                "P2067": "+18.0106U483261",
                "S887": "Q113907573",
                "s233": f'"{WATER_SMILES}"',
            },
        )
        self.assertEqual(
            transform_smiles_to_mass(
                {"structure": "Q283", "smiles_canonical": WATER_SMILES},
                decimals=4,
                include_qualifier=False,
                include_source_value=False,
            ),
            {"qid": "Q283", "P2067": "+18.0106U483261", "S887": "Q113907573"},
        )
        self.assertEqual(
            transform_smiles_to_average_mass(
                {"structure": "Q283", "smiles_canonical": WATER_SMILES},
                decimals=2,
            ),
            {
                "qid": "Q283",
                "P2067": "+18.02U483261",
                "S887": "Q113907573",
                "s233": f'"{WATER_SMILES}"',
            },
        )
        self.assertEqual(
            transform_inchi_to_mass(
                {"structure": "Q283", "inchi": WATER_INCHI},
                decimals=4,
                include_qualifier=False,
            ),
            {
                "qid": "Q283",
                "P2067": "+18.0106U483261",
                "S887": "Q123137214",
                "s234": f'"{WATER_INCHI}"',
            },
        )
        self.assertEqual(
            transform_inchi_to_mass(
                {"structure": "Q283", "inchi": WATER_INCHI},
                decimals=4,
                include_qualifier=False,
                include_source_value=False,
            ),
            {"qid": "Q283", "P2067": "+18.0106U483261", "S887": "Q123137214"},
        )
        self.assertEqual(
            transform_inchi_to_average_mass(
                {"structure": "Q283", "inchi": WATER_INCHI},
                decimals=2,
            ),
            {
                "qid": "Q283",
                "P2067": "+18.02U483261",
                "S887": "Q123137214",
                "s234": f'"{WATER_INCHI}"',
            },
        )
        self.assertEqual(
            transform_smiles_mass_to_smiles_mass(
                {"structure": "Q283", "smiles": WATER_SMILES, "mass": "18.02"},
                exact=False,
                decimals=2,
            ),
            None,
        )
        self.assertEqual(
            transform_smiles_mass_to_smiles_mass(
                {"structure": "Q283", "smiles": WATER_SMILES, "mass": "99.0"},
                exact=False,
                decimals=2,
            ),
            {
                "qid": "Q283",
                "-P2067": "+99.0U483261",
                "P2067": "+18.02U483261",
                "S887": "Q123282952",
                "s2017": f'"{WATER_SMILES}"',
            },
        )
        self.assertEqual(
            transform_smiles_mass_to_smiles_mass(
                {
                    "structure": "Q283",
                    "smiles_canonical": WATER_SMILES,
                    "mass": "99.0",
                },
                exact=False,
                decimals=2,
            ),
            {
                "qid": "Q283",
                "-P2067": "+99.0U483261",
                "P2067": "+18.02U483261",
                "S887": "Q113907573",
                "s233": f'"{WATER_SMILES}"',
            },
        )
        self.assertIsNone(
            transform_smiles_mass_to_smiles_mass(
                {"structure": "Q283", "smiles": WATER_SMILES, "mass": "19.0"},
                tol=2.0,
            ),
        )
        self.assertIsNotNone(
            transform_smiles_mass_to_smiles_mass(
                {"structure": "Q283", "smiles": WATER_SMILES, "mass": "18.015"},
                protect_average_mass=False,
                include_qualifier=False,
            ),
        )
        self.assertEqual(
            transform_inchi_mass_to_inchi_mass(
                {"structure": "Q283", "inchi": WATER_INCHI, "mass": "99.0"},
                exact=False,
                decimals=2,
            ),
            {
                "qid": "Q283",
                "-P2067": "+99.0U483261",
                "P2067": "+18.02U483261",
                "S887": "Q123137214",
                "s234": f'"{WATER_INCHI}"',
            },
        )
        self.assertIsNone(
            transform_inchi_mass_to_inchi_mass(
                {"structure": "Q283", "inchi": WATER_INCHI, "mass": "19.0"},
                tol=2.0,
            ),
        )
        self.assertNotIn(
            "qal1013",
            transform_inchi_mass_to_inchi_mass(
                {"structure": "Q283", "inchi": WATER_INCHI, "mass": "99.0"},
                include_qualifier=False,
            )
            or {},
        )
        self.assertIsNotNone(
            transform_inchi_mass_to_inchi_mass(
                {"structure": "Q283", "inchi": WATER_INCHI, "mass": "18.015"},
                protect_average_mass=False,
            ),
        )
        self.assertIsNone(
            transform_inchi_mass_to_inchi_mass(
                {
                    "structure": "Q83082221",
                    "inchi": HEXABROMOETHANE_INCHI,
                    "mass": "+497.51002260000007",
                },
                fix_overprecision=False,
            ),
        )

        # smiles_canonical and smiles_isomeric fallbacks for formula & inchi
        self.assertEqual(
            transform_formula_to_formula({
                "structure": "Q153",
                "smiles_canonical": "CCO",
                "formula": "C2H6O",
            }),
            {
                "qid": "Q153",
                "-P274": '"C2H6O"',
                "P274": '"C₂H₆O"',
                "S887": "Q113907573",
                "s233": '"CCO"',
            },
        )
        self.assertEqual(
            transform_smiles_to_formula({
                "structure": "Q153",
                "smiles_isomeric": "CCO",
            }),
            {
                "qid": "Q153",
                "P274": '"C₂H₆O"',
                "S887": "Q123282952",
                "s2017": '"CCO"',
            },
        )
        self.assertEqual(
            transform_smiles_to_formula({
                "structure": "Q153",
                "smiles_canonical": "CCO",
            }),
            {
                "qid": "Q153",
                "P274": '"C₂H₆O"',
                "S887": "Q113907573",
                "s233": '"CCO"',
            },
        )
        self.assertEqual(
            transform_smiles_to_inchi({
                "structure": "Q153",
                "smiles_isomeric": "CCO",
            }),
            {
                "qid": "Q153",
                "P234": '"InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3"',
                "S887": "Q123282952",
                "s2017": '"CCO"',
            },
        )
        self.assertEqual(
            transform_smiles_to_inchi({
                "structure": "Q153",
                "smiles_canonical": "CCO",
            }),
            {
                "qid": "Q153",
                "P234": '"InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3"',
                "S887": "Q113907573",
                "s233": '"CCO"',
            },
        )
        self.assertEqual(
            transform_smiles_to_inchi(
                {"structure": "Q153", "smiles_canonical": "CCO"},
                include_source_value=False,
            ),
            {
                "qid": "Q153",
                "P234": '"InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3"',
                "S887": "Q113907573",
            },
        )

        # Direct tests for build_heuristic_reference and extract_smiles_input
        from smartclass.resources.wikidata.transforms._mass import (
            HEURISTIC_ISOMERIC_SMILES_QID,
            HEURISTIC_SMILES_QID,
            build_heuristic_reference,
            extract_smiles_input,
        )

        self.assertEqual(
            build_heuristic_reference(HEURISTIC_SMILES_QID, "CCO"),
            {"S887": HEURISTIC_SMILES_QID, "s233": '"CCO"'},
        )
        self.assertEqual(
            build_heuristic_reference(HEURISTIC_SMILES_QID, None),
            {"S887": HEURISTIC_SMILES_QID},
        )
        self.assertEqual(
            build_heuristic_reference(
                HEURISTIC_SMILES_QID,
                "CCO",
                include_source_value=False,
            ),
            {"S887": HEURISTIC_SMILES_QID},
        )
        self.assertEqual(
            build_heuristic_reference("Q999999", "CCO"),
            {"S887": "Q999999"},
        )
        self.assertEqual(
            extract_smiles_input({"smiles_isomeric": "CC", "smiles": "C"}),
            ("CC", HEURISTIC_ISOMERIC_SMILES_QID),
        )
        self.assertEqual(
            extract_smiles_input({"smiles": "C", "smiles_canonical": "O"}),
            ("C", HEURISTIC_SMILES_QID),
        )
        self.assertEqual(
            extract_smiles_input({"smiles_canonical": "O"}),
            ("O", HEURISTIC_SMILES_QID),
        )
        self.assertEqual(extract_smiles_input({}), ("", HEURISTIC_SMILES_QID))

        # Chiral tautomer verifies isomeric=False vs isomeric=True forwarding
        chiral_taut_c = transform_smiles_c_to_smiles_c_tauto({
            "structure": "Q10",
            "smiles_canonical": "OC(=N)C[C@H](C)O",
        })
        assert chiral_taut_c is not None
        self.assertNotIn("@", chiral_taut_c["P233"])

        chiral_taut_i = transform_smiles_i_to_smiles_i_tauto({
            "structure": "Q10",
            "smiles_isomeric": "OC(=N)C[C@H](C)O",
        })
        assert chiral_taut_i is not None
        self.assertIn("@", chiral_taut_i["P2017"])

        # Exact 1500-character InChI length boundary (1499 allowed, 1500 skipped)
        from unittest.mock import patch

        with patch(
            "smartclass.resources.wikidata.transforms.transform_smiles_to_inchi.convert_smiles_to_inchi",
            return_value="InChI=1S/" + "a" * (1499 - 9),
        ):
            res_1499 = transform_smiles_to_inchi({"structure": "Q999", "smiles": "CCO"})
        assert res_1499 is not None
        self.assertIn("P234", res_1499)

        with patch(
            "smartclass.resources.wikidata.transforms.transform_smiles_to_inchi.convert_smiles_to_inchi",
            return_value="InChI=1S/" + "a" * (1500 - 9),
        ):
            self.assertIsNone(
                transform_smiles_to_inchi({"structure": "Q999", "smiles": "CCO"}),
            )

    def test_no_mass_for_structures_with_undefined_atoms(self) -> None:
        """Generic structures have no molecular mass."""
        for exact in (True, False):
            self.assertIsNone(convert_smiles_to_mass("*CC(=O)O", exact=exact))

    def test_average_mass_qualified_as_monoisotopic_is_replaced(self) -> None:
        """The average mass is only a valid value without the monoisotopic qualifier."""
        result = {"structure": "Q153", "smiles_isomeric": "CCO", "mass": "46.069"}
        self.assertIsNone(transform_smiles_mass_to_smiles_mass(result))
        fixed = transform_smiles_mass_to_smiles_mass({
            **result,
            "criterion": "Q3297559",
        })
        assert fixed is not None
        self.assertEqual(fixed["P2067"], "+46.041865U483261")


if __name__ == "__main__":
    unittest.main()
