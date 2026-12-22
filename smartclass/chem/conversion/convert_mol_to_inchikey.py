"""Convert RDKit Mol objects to InChIKey."""

from __future__ import annotations

from rdkit.Chem import Mol, MolToInchiKey

__all__ = [
    "convert_mol_to_inchikey",
]


def convert_mol_to_inchikey(mol: Mol | None) -> str | None:
    """Convert an RDKit Mol object to an InChIKey.

    Parameters
    ----------
    mol : Mol | None
        RDKit Mol object.

    Returns
    -------
    str | None
        InChIKey string, or ``None`` if ``mol`` is ``None`` or conversion fails.
    """
    if mol is None:
        return None
    result = MolToInchiKey(mol)
    return result or None
