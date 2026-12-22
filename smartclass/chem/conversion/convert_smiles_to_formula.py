"""Convert a structure SMILES to a molecular formula."""

from __future__ import annotations

from smartclass.chem.conversion.convert_mol_to_formula import convert_mol_to_formula
from smartclass.chem.conversion.convert_smiles_to_mol import convert_smiles_to_mol

__all__ = [
    "convert_smiles_to_formula",
]


def convert_smiles_to_formula(smiles: str | None) -> str | None:
    """Convert a structure SMILES to a molecular formula.

    Parameters
    ----------
    smiles : str | None
        SMILES string.

    Returns
    -------
    str | None
        Molecular formula string, or ``None`` if parsing fails.
    """
    mol = convert_smiles_to_mol(smiles)
    if mol is None:
        return None
    return convert_mol_to_formula(mol)


if __name__ == "__main__":
    smiles_to_test = ["N[C@@H](CCCNC(N)=N)C(O)=O"]

    for smiles in smiles_to_test:
        convert_smiles_to_formula(smiles)
