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

        # Dummy atom '*' has mass 0 in RDKit
        dummy_mol = convert_smiles_to_mol("*")
        assert dummy_mol is not None
        self.assertEqual(convert_mol_to_mass(dummy_mol), 0.0)
        self.assertIsNone(
            transform_smiles_to_mass(
                {"structure": "http://www.wikidata.org/entity/Q1", "smiles": "*"},
            ),
        )

        with self.assertRaises(ValueError):
            convert_mol_to_mass(dummy_mol, decimals=-2)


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
            },
        )
        assert exact_row is not None
        self.assertEqual(list(exact_row.keys()), ["qid", "P2067", "qal1013", "S887"])

        iso_row = transform_smiles_to_mass({
            "structure": "http://www.wikidata.org/entity/Q83082221",
            "smiles_isomeric": HEXABROMOETHANE_SMILES,
        })
        assert iso_row is not None
        self.assertEqual(iso_row["S887"], "Q123282952")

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
            },
        )
        assert inchi_exact is not None
        self.assertEqual(
            list(inchi_exact.keys()),
            ["qid", "P2067", "qal1013", "S887"],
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
            {"qid": "Q153", "P233": '"CCO"', "S887": "Q123137214"},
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
            {"qid": "Q4", "P233": '"CC(N)C(=O)O"', "S887": "Q123282952"},
        )

    def test_formula_inchi_and_check_smiles_transforms(self) -> None:
        """Formula, InChI, and check_smiles transforms emit expected records."""
        self.assertEqual(
            transform_smiles_to_formula({
                "structure": "http://www.wikidata.org/entity/Q153",
                "smiles": "CCO",
            }),
            {"qid": "Q153", "P274": '"C₂H₆O"', "S887": "Q113907573"},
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


if __name__ == "__main__":
    unittest.main()
