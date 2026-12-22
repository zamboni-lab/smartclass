"""Convert a structure InChI to monoisotopic exact mass or average molecular weight."""

from __future__ import annotations

from smartclass.chem.conversion.convert_inchi_to_mol import convert_inchi_to_mol
from smartclass.chem.conversion.convert_mol_to_mass import convert_mol_to_mass

__all__ = [
    "convert_inchi_to_mass",
]


def convert_inchi_to_mass(
    inchi: str | None,
    *,
    exact: bool = True,
    decimals: int | None = None,
) -> float | None:
    """Convert an InChI string to monoisotopic exact mass or average molecular weight.

    Parameters
    ----------
    inchi : str | None
        InChI string.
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
    if not inchi or not isinstance(inchi, str):
        return None
    mol = convert_inchi_to_mol(inchi)
    if mol is None:
        return None
    return convert_mol_to_mass(mol, exact=exact, decimals=decimals)


if __name__ == "__main__":
    inchis_to_test = [
        "InChI=1S/C16H22O9/c1-2-7-8-3-4-22-14(21)9(8)6-23-15(7)25-16-13(20)12(19)11(18)10(5-17)24-16/h2,6-8,10-13,15-20H,1,3-5H2/t7-,8+,10-,11-,12+,13-,15+,16+/m1/s1",
    ]

    for inchi in inchis_to_test:
        convert_inchi_to_mass(inchi)
