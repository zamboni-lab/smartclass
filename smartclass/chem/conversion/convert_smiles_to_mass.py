"""Convert a structure SMILES to monoisotopic exact mass or average molecular weight."""

from __future__ import annotations

from smartclass.chem.conversion.convert_mol_to_mass import convert_mol_to_mass
from smartclass.chem.conversion.convert_smiles_to_mol import convert_smiles_to_mol

__all__ = [
    "convert_smiles_to_mass",
]


def convert_smiles_to_mass(
    smiles: str | None,
    *,
    exact: bool = True,
    decimals: int | None = None,
) -> float | None:
    """Convert a SMILES string to monoisotopic exact mass or average molecular weight.

    Parameters
    ----------
    smiles : str | None
        SMILES string.
    exact : bool
        If True, compute monoisotopic exact mass. If False, compute average
        molecular weight. Default is True.
    decimals : int | None
        Decimal places to round the result to. Defaults to 6 for monoisotopic
        exact mass and 3 for average molecular weight.

    Returns
    -------
    float | None
        Rounded mass in daltons, or ``None`` if parsing fails.
    """
    if not smiles or not isinstance(smiles, str):
        return None
    mol = convert_smiles_to_mol(smiles)
    if mol is None:
        return None
    return convert_mol_to_mass(mol, exact=exact, decimals=decimals)


if __name__ == "__main__":
    smiles_to_test = ["N[C@@H](CCCNC(N)=N)C(O)=O"]

    for smiles in smiles_to_test:
        convert_smiles_to_mass(smiles)
