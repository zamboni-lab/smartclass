"""Convert a structure MOL to CXSMILES."""

from __future__ import annotations

from rdkit.Chem import Mol, MolToCXSmiles

__all__ = [
    "convert_mol_to_cxsmiles",
]


def convert_mol_to_cxsmiles(mol: Mol | None) -> str | None:
    """Convert a structure MOL to CXSMILES.

    Parameters
    ----------
    mol : Mol | None
        RDKit Mol object.

    Returns
    -------
    str | None
        CXSMILES string, or ``None`` if ``mol`` is ``None`` or conversion fails.
    """
    if mol is None:
        return None
    result = MolToCXSmiles(mol)
    return result or None
