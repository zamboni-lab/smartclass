"""Tests for chemical similarity functions (MCS, myopic MCES, structural similarity)."""

from __future__ import annotations

import unittest
from typing import Any, cast

from rdkit import Chem

from smartclass.chem.similarity.calculate_mcs import calculate_mcs
from smartclass.chem.similarity.calculate_myopic_mces import calculate_myopic_mces
from smartclass.chem.similarity.calculate_structural_similarity import (
    _default_rascal_options,
    calculate_structural_similarity,
)
from smartclass.exceptions import InvalidInputError


class TestSimilarityFunctions(unittest.TestCase):
    """Test MCS, myopic MCES, and structural similarity wrappers."""

    def test_calculate_mcs_validation_and_results(self) -> None:
        """calculate_mcs requires at least 2 mols and finds expected scaffold."""
        ethanol = Chem.MolFromSmiles("CCO")
        propanol = Chem.MolFromSmiles("CCCO")
        butanol = Chem.MolFromSmiles("CCCCO")
        assert ethanol is not None and propanol is not None and butanol is not None

        with self.assertRaises(InvalidInputError):
            calculate_mcs([])
        with self.assertRaises(InvalidInputError):
            calculate_mcs([ethanol])

        mcs = calculate_mcs([ethanol, propanol, butanol])
        self.assertEqual(mcs.numAtoms, 3)
        self.assertEqual(mcs.numBonds, 2)

        mcs_explicit = calculate_mcs(
            [ethanol, propanol],
            threshold=1.0,
            ring_matches_ring_only=True,
            timeout=10,
        )
        self.assertEqual(mcs_explicit.numAtoms, 3)
        self.assertEqual(mcs_explicit.numBonds, 2)

    def test_calculate_myopic_mces_validation_and_distances(self) -> None:
        """calculate_myopic_mces validates both SMILES and forwards threshold/solver."""
        with self.assertRaises(InvalidInputError) as ctx1:
            calculate_myopic_mces("INVALID@@@", "CCO")
        self.assertEqual(ctx1.exception.parameter, "s_1")
        self.assertEqual(ctx1.exception.value, "INVALID@@@")
        self.assertEqual(ctx1.exception.reason, "Invalid SMILES string")

        with self.assertRaises(InvalidInputError) as ctx2:
            calculate_myopic_mces("CCO", "INVALID_2")
        self.assertEqual(ctx2.exception.parameter, "s_2")
        self.assertEqual(ctx2.exception.value, "INVALID_2")
        self.assertEqual(ctx2.exception.reason, "Invalid SMILES string")

        idx, dist, elapsed, dtype = calculate_myopic_mces("CCO", "CCCO")
        self.assertEqual(idx, 0)
        self.assertEqual(dist, 1.0)
        self.assertGreaterEqual(elapsed, 0.0)
        self.assertEqual(dtype, 1)

        _, dist_same, _, _ = calculate_myopic_mces(
            "CCO",
            "CCO",
            threshold=2,
            solver="COIN_CMD",
        )
        self.assertEqual(dist_same, 0.0)

    def test_calculate_structural_similarity_defaults_and_guards(self) -> None:
        """Check default Rascal options, explicit options, and None guards."""
        from rdkit.Chem import rdRascalMCES

        opts = _default_rascal_options()
        self.assertTrue(opts.returnEmptyMCES)
        self.assertEqual(opts.similarityThreshold, 0.0)

        ethanol = Chem.MolFromSmiles("CCO")
        benzene = Chem.MolFromSmiles("c1ccccc1")
        assert ethanol is not None and benzene is not None
        none_mol = cast(Any, None)

        with self.assertRaises(InvalidInputError) as ctx1:
            calculate_structural_similarity(none_mol, benzene)
        self.assertEqual(ctx1.exception.parameter, "mol_1/mol_2")
        self.assertEqual(ctx1.exception.reason, "Molecules must not be None")

        with self.assertRaises(InvalidInputError) as ctx2:
            calculate_structural_similarity(ethanol, none_mol)
        self.assertEqual(ctx2.exception.parameter, "mol_1/mol_2")

        res_default = calculate_structural_similarity(ethanol, benzene)
        self.assertIsInstance(res_default, list)
        self.assertEqual(len(res_default), 1)

        strict_opts = rdRascalMCES.RascalOptions()
        strict_opts.similarityThreshold = 0.99
        strict_opts.returnEmptyMCES = False
        self.assertEqual(
            calculate_structural_similarity(ethanol, benzene, options=strict_opts),
            [],
        )


if __name__ == "__main__":
    unittest.main()
