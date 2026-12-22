"""Convert a structure MOL to SMILES."""

from __future__ import annotations

from rdkit.Chem import Mol, MolToSmiles

__all__ = [
    "convert_mol_to_smiles",
]


def convert_mol_to_smiles(mol: Mol | None) -> str | None:
    """Convert a structure MOL to SMILES.

    Parameters
    ----------
    mol : Mol | None
        RDKit Mol object.

    Returns
    -------
    str | None
        SMILES string, or ``None`` if ``mol`` is ``None`` or conversion fails.
    """
    if mol is None:
        return None
    result = MolToSmiles(mol)
    return result or None
