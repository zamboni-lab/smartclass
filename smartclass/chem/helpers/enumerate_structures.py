"""Enumerate structural variants of molecules."""

from __future__ import annotations

from rdkit import Chem
from rdkit.Chem import Mol, rdMolEnumerator

from smartclass.logging import get_logger

__all__ = [
    "enumerate_structures",
]

logger = get_logger(__name__)


def _has_query_enumeration_features(mol: Mol) -> bool:
    """Return True if a molecule appears to carry R-group, S-group, or atom-label queries."""
    if Chem.GetMolSubstanceGroups(mol):
        return True
    return any(
        atom.HasProp("_MolFileRLabel") or atom.HasProp("atomLabel")
        for atom in mol.GetAtoms()
    )


def enumerate_structures(mol: Mol) -> list[Mol]:
    """Enumerate structural variants of a molecule.

    Uses RDKit's MolEnumerator to generate structural variants
    (e.g., for handling link nodes, positional variation, or R-groups in queries).

    Parameters
    ----------
    mol : Mol
        Mol object to enumerate.

    Returns
    -------
    list[Mol]
        Enumerated Mol objects, falling back to ``[mol]`` if enumeration fails
        or produces no results.
    """
    try:
        enumerated_mols = rdMolEnumerator.Enumerate(mol)
    except Exception as e:  # noqa: BLE001 - enumeration must never fail hard
        if _has_query_enumeration_features(mol):
            logger.warning(f"Enumeration failed for query molecule: {e}")
        else:
            logger.debug(f"Enumeration failed: {e}")
        return [mol]

    if not enumerated_mols:
        if _has_query_enumeration_features(mol):
            logger.warning(
                "Enumeration returned no variants for query molecule; using original query.",
            )
        return [mol]

    return list(enumerated_mols)
