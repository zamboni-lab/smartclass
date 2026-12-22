"""Convert a structure MOL to molecular formula."""

from __future__ import annotations

from rdkit.Chem import Mol
from rdkit.Chem.rdMolDescriptors import CalcMolFormula

__all__ = [
    "convert_mol_to_formula",
]


def convert_mol_to_formula(mol: Mol | None) -> str | None:
    """Convert a structure MOL to molecular formula.

    Parameters
    ----------
    mol : Mol | None
        RDKit Mol object.

    Returns
    -------
    str | None
        Molecular formula string, or ``None`` if ``mol`` is ``None`` or conversion fails.
    """
    if mol is None:
        return None
    result = CalcMolFormula(mol)
    return result or None
