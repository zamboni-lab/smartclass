"""Tests for chemical conversion functions."""

from __future__ import annotations

import unittest

from rdkit.Chem import Mol


class TestConvertSmilesToMol(unittest.TestCase):
    """Test SMILES to Mol conversion."""

    def test_valid_smiles(self):
        """Test conversion of valid SMILES."""
        from smartclass.chem.conversion.convert_smiles_to_mol import (
            convert_smiles_to_mol,
        )

        mol = convert_smiles_to_mol("CCO")

        self.assertIsInstance(mol, Mol)

    def test_invalid_smiles_returns_none(self):
        """Test invalid SMILES returns None."""
        from smartclass.chem.conversion.convert_smiles_to_mol import (
            convert_smiles_to_mol,
        )

        mol = convert_smiles_to_mol("invalid_smiles_xyz")

        self.assertIsNone(mol)

    def test_empty_string_returns_none(self):
        """Test empty string returns None."""
        from smartclass.chem.conversion.convert_smiles_to_mol import (
            convert_smiles_to_mol,
        )

        mol = convert_smiles_to_mol("")

        self.assertIsNone(mol)

    def test_none_input_returns_none(self):
        """Test None input returns None."""
        from smartclass.chem.conversion.convert_smiles_to_mol import (
            convert_smiles_to_mol,
        )

        mol = convert_smiles_to_mol(None)

        self.assertIsNone(mol)

    def test_complex_smiles(self):
        """Test conversion of complex organic molecule."""
        from smartclass.chem.conversion.convert_smiles_to_mol import (
            convert_smiles_to_mol,
        )

        # Caffeine SMILES
        caffeine = "CN1C=NC2=C1C(=O)N(C(=O)N2C)C"
        mol = convert_smiles_to_mol(caffeine)

        self.assertIsInstance(mol, Mol)


class TestConvertMolToSmiles(unittest.TestCase):
    """Test Mol to SMILES conversion."""

    def test_mol_to_smiles(self):
        """Test conversion from Mol to SMILES."""
        from smartclass.chem.conversion.convert_mol_to_smiles import (
            convert_mol_to_smiles,
        )
        from smartclass.chem.conversion.convert_smiles_to_mol import (
            convert_smiles_to_mol,
        )

        mol = convert_smiles_to_mol("CCO")
        assert mol is not None
        smiles = convert_mol_to_smiles(mol)

        self.assertIsInstance(smiles, str)
        assert smiles is not None
        self.assertTrue(len(smiles) > 0)


class TestConvertMolToInchikey(unittest.TestCase):
    """Test Mol to InChIKey conversion."""

    def test_mol_to_inchikey(self):
        """Test conversion from Mol to InChIKey."""
        from smartclass.chem.conversion.convert_mol_to_inchikey import (
            convert_mol_to_inchikey,
        )
        from smartclass.chem.conversion.convert_smiles_to_mol import (
            convert_smiles_to_mol,
        )

        mol = convert_smiles_to_mol("CCO")
        assert mol is not None
        inchikey = convert_mol_to_inchikey(mol)

        self.assertIsInstance(inchikey, str)
        assert inchikey is not None
        # InChIKey format: 14 chars + hyphen + 10 chars + hyphen + 1 char
        self.assertEqual(len(inchikey), 27)
        self.assertIn("-", inchikey)


class TestConvertInchiToSmiles(unittest.TestCase):
    """Test InChI to SMILES conversion."""

    def test_valid_inchi(self):
        """Test conversion of valid InChI."""
        from smartclass.chem.conversion.convert_inchi_to_smiles import (
            convert_inchi_to_smiles,
        )

        # Ethanol InChI
        inchi = "InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3"
        smiles = convert_inchi_to_smiles(inchi)

        self.assertIsInstance(smiles, str)
        assert smiles is not None
        self.assertTrue(len(smiles) > 0)

    def test_invalid_inchi_returns_none(self):
        """Test invalid InChI returns None."""
        from smartclass.chem.conversion.convert_inchi_to_smiles import (
            convert_inchi_to_smiles,
        )

        smiles = convert_inchi_to_smiles("invalid_inchi")

        self.assertIsNone(smiles)


class TestRoundTripConversions(unittest.TestCase):
    """Test round-trip conversions preserve structure identity."""

    def test_smiles_to_mol_to_smiles(self):
        """Test SMILES -> Mol -> SMILES preserves structure."""
        from smartclass.chem.conversion.convert_mol_to_inchikey import (
            convert_mol_to_inchikey,
        )
        from smartclass.chem.conversion.convert_mol_to_smiles import (
            convert_mol_to_smiles,
        )
        from smartclass.chem.conversion.convert_smiles_to_mol import (
            convert_smiles_to_mol,
        )

        original_smiles = "c1ccccc1"  # Benzene
        mol = convert_smiles_to_mol(original_smiles)
        assert mol is not None
        result_smiles = convert_mol_to_smiles(mol)

        # Convert both to InChIKey for comparison (canonical)
        mol1 = convert_smiles_to_mol(original_smiles)
        mol2 = convert_smiles_to_mol(result_smiles)

        assert mol1 is not None
        assert mol2 is not None

        self.assertEqual(
            convert_mol_to_inchikey(mol1),
            convert_mol_to_inchikey(mol2),
        )


class TestAdditionalConversions(unittest.TestCase):
    """Test sanitize=False, SMARTS parsing, canonicalization, and None guards."""

    def test_smiles_to_mol_sanitize_false(self) -> None:
        """sanitize=False parses hypervalent/unsanitized SMILES without raising."""
        from smartclass.chem.conversion.convert_smiles_to_mol import (
            convert_smiles_to_mol,
        )

        # Pentavalent carbon fails standard sanitization but parses with sanitize=False
        self.assertIsNone(convert_smiles_to_mol("C(C)(C)(C)(C)C", sanitize=True))
        mol = convert_smiles_to_mol("C(C)(C)(C)(C)C", sanitize=False)
        self.assertIsInstance(mol, Mol)

    def test_smarts_to_mol_guards_and_all_mia_patterns(self) -> None:
        """convert_smarts_to_mol handles empty/None and parses all 99 MIA patterns."""
        from pathlib import Path

        import polars

        from smartclass.chem.conversion.convert_smarts_to_mol import (
            convert_smarts_to_mol,
        )

        self.assertIsNone(convert_smarts_to_mol(None))
        self.assertIsNone(convert_smarts_to_mol(""))

        mia_path = (
            Path(__file__).resolve().parent.parent
            / "smartclass"
            / "data"
            / "mia_smarts.tsv"
        )
        df = polars.read_csv(mia_path, separator="\t")
        self.assertEqual(len(df), 99)
        failures = [
            row["class_id"]
            for row in df.iter_rows(named=True)
            if convert_smarts_to_mol(row["class_smarts"]) is None
        ]
        self.assertEqual(failures, [])

    def test_smiles_to_canonical_smiles_strips_isotopes(self) -> None:
        """Canonical non-isomeric SMILES strips explicit isotopic labels and stereo."""
        from smartclass.chem.conversion.convert_smiles_to_canonical_smiles import (
            convert_smiles_to_canonical_smiles,
        )

        self.assertEqual(convert_smiles_to_canonical_smiles("[13CH3]C"), "CC")
        self.assertEqual(
            convert_smiles_to_canonical_smiles("N[C@@H](C)C(=O)O"),
            "CC(N)C(=O)O",
        )
        self.assertIsNone(convert_smiles_to_canonical_smiles(None))
        self.assertIsNone(convert_smiles_to_canonical_smiles(""))

    def test_none_guards_across_conversions(self) -> None:
        """All convert_*_to_* helpers return None safely for None inputs."""
        from typing import Any, cast

        from smartclass.chem.conversion import (
            convert_inchi_to_inchikey,
            convert_inchi_to_mass,
            convert_inchi_to_mol,
            convert_inchi_to_smiles,
            convert_mol_to_cxsmiles,
            convert_mol_to_formula,
            convert_mol_to_inchi,
            convert_mol_to_inchikey,
            convert_mol_to_mass,
            convert_mol_to_smarts,
            convert_mol_to_smiles,
            convert_molblock_to_mol,
            convert_name_and_molblock_to_cxsmiles,
            convert_smarts_to_mol,
            convert_smiles_to_canonical_smiles,
            convert_smiles_to_formula,
            convert_smiles_to_inchi,
            convert_smiles_to_mass,
            convert_smiles_to_mol,
        )

        none_str = cast(Any, None)
        self.assertIsNone(convert_inchi_to_inchikey(None))
        self.assertIsNone(convert_inchi_to_mass(None))
        self.assertIsNone(convert_inchi_to_mol(None))
        self.assertIsNone(convert_inchi_to_smiles(None))
        self.assertIsNone(convert_mol_to_cxsmiles(None))
        self.assertIsNone(convert_mol_to_formula(None))
        self.assertIsNone(convert_mol_to_inchi(None))
        self.assertIsNone(convert_mol_to_inchikey(None))
        self.assertIsNone(convert_mol_to_mass(None))
        self.assertIsNone(convert_mol_to_smarts(None))
        self.assertIsNone(convert_mol_to_smiles(None))
        self.assertIsNone(convert_molblock_to_mol(None))
        self.assertEqual(
            convert_name_and_molblock_to_cxsmiles(("x", none_str)),
            ("x", None),
        )
        self.assertIsNone(convert_smarts_to_mol(None))
        self.assertIsNone(convert_smiles_to_canonical_smiles(None))
        self.assertIsNone(convert_smiles_to_formula(None))
        self.assertIsNone(convert_smiles_to_inchi(None))
        self.assertIsNone(convert_smiles_to_mass(None))
        self.assertIsNone(convert_smiles_to_mol(None))

    def test_remaining_conversion_paths(self) -> None:
        """Test valid/invalid paths for InChIKey, CXSMILES, molblock, SMARTS fallback, and decimals=0."""
        from rdkit import Chem

        from smartclass.chem.conversion import (
            convert_inchi_to_inchikey,
            convert_mol_to_cxsmiles,
            convert_molblock_to_mol,
            convert_name_and_molblock_to_cxsmiles,
            convert_smarts_to_mol,
            convert_smiles_to_canonical_smiles,
            format_mass,
        )

        self.assertEqual(
            convert_inchi_to_inchikey("InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3"),
            "LFQSCWFLJHTTHZ-UHFFFAOYSA-N",
        )
        self.assertIsNone(convert_inchi_to_inchikey("not_an_inchi"))

        enhanced = Chem.MolFromSmiles("C[C@H](O)F |&1:1|")
        assert enhanced is not None
        cx = convert_mol_to_cxsmiles(enhanced)
        assert cx is not None
        self.assertIn("|&1:1|", cx)

        ethanol = Chem.MolFromSmiles("CCO")
        assert ethanol is not None
        self.assertEqual(convert_mol_to_cxsmiles(ethanol), "CCO")
        self.assertIsNone(convert_mol_to_cxsmiles(Chem.Mol()))

        self.assertEqual(format_mass(18.015, decimals=0), "18")
        self.assertEqual(format_mass(100.0, decimals=0), "100")

        molblock = Chem.MolToMolBlock(ethanol)
        parsed = convert_molblock_to_mol(molblock)
        assert parsed is not None
        self.assertEqual(parsed.GetNumAtoms(), 3)
        self.assertIsNone(convert_molblock_to_mol("not a molblock"))
        name, cx_from_block = convert_name_and_molblock_to_cxsmiles(
            ("ethanol", molblock),
        )
        self.assertEqual(name, "ethanol")
        assert cx_from_block is not None
        self.assertTrue(cx_from_block.startswith("CCO |"))

        self.assertIsNone(convert_smarts_to_mol("[INVALID_SMARTS"))
        ts_mol = convert_smarts_to_mol("[Ts]")
        assert ts_mol is not None
        self.assertEqual(ts_mol.GetAtomWithIdx(0).GetAtomicNum(), 117)

        self.assertIsNone(convert_smiles_to_canonical_smiles("INVALID_SMILES"))


if __name__ == "__main__":
    unittest.main()
