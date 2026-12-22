"""Convert a structure MOL to SMARTS."""

from __future__ import annotations

from rdkit.Chem import Mol, MolToSmarts

__all__ = [
    "convert_mol_to_smarts",
]


def convert_mol_to_smarts(mol: Mol | None) -> str | None:
    """Convert a structure MOL to SMARTS.

    Parameters
    ----------
    mol : Mol | None
        RDKit Mol object.

    Returns
    -------
    str | None
        SMARTS string, or ``None`` if ``mol`` is ``None`` or conversion fails.
    """
    if mol is None:
        return None
    result = MolToSmarts(mol)
    return result or None
