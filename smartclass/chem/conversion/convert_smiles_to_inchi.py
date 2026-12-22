"""Convert a structure SMILES to InChI."""

from __future__ import annotations

from smartclass.chem.conversion.convert_mol_to_inchi import convert_mol_to_inchi
from smartclass.chem.conversion.convert_smiles_to_mol import convert_smiles_to_mol

__all__ = [
    "convert_smiles_to_inchi",
]


def convert_smiles_to_inchi(smiles: str | None) -> str | None:
    """Convert a structure SMILES to InChI.

    Parameters
    ----------
    smiles : str | None
        SMILES string.

    Returns
    -------
    str | None
        InChI string, or ``None`` if parsing fails.
    """
    mol = convert_smiles_to_mol(smiles)
    if mol is None:
        return None
    return convert_mol_to_inchi(mol)


if __name__ == "__main__":
    smiles_to_test = ["N[C@@H](CCCNC(N)=N)C(O)=O"]

    for smiles in smiles_to_test:
        convert_smiles_to_inchi(smiles)
