"""Convert a structure SMILES to canonical (non-isomeric) SMILES."""

from __future__ import annotations

from rdkit.Chem import MolToSmiles, RemoveStereochemistry

from smartclass.chem.conversion.convert_smiles_to_mol import convert_smiles_to_mol

__all__ = [
    "convert_smiles_to_canonical_smiles",
]


def convert_smiles_to_canonical_smiles(smiles: str | None) -> str | None:
    """Convert a SMILES string to canonical non-isomeric SMILES.

    Strips both stereochemistry and isotope specifications.

    Parameters
    ----------
    smiles : str | None
        SMILES string.

    Returns
    -------
    str | None
        Canonical non-isomeric SMILES string, or ``None`` if parsing fails.
    """
    if not smiles or not isinstance(smiles, str):
        return None
    mol = convert_smiles_to_mol(smiles)
    if mol is None:
        return None
    RemoveStereochemistry(mol)
    result = MolToSmiles(mol, isomericSmiles=False)
    return result or None


if __name__ == "__main__":
    smiles_to_test = ["N[C@@H](CCCNC(N)=N)C(O)=O"]

    for smiles in smiles_to_test:
        convert_smiles_to_canonical_smiles(smiles)
