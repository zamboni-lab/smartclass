"""Convert a structure MOL to InChI."""

from __future__ import annotations

from rdkit.Chem import Mol, MolToInchi

__all__ = [
    "convert_mol_to_inchi",
]


def convert_mol_to_inchi(mol: Mol | None) -> str | None:
    """Convert a structure MOL to InChI.

    Parameters
    ----------
    mol : Mol | None
        RDKit Mol object.

    Returns
    -------
    str | None
        InChI string, or ``None`` if ``mol`` is ``None`` or conversion fails.
    """
    if mol is None:
        return None
    result = MolToInchi(mol)
    return result or None
