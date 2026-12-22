"""Convert a structure InChI to MOL."""

from __future__ import annotations

from rdkit.Chem import Mol, MolFromInchi

__all__ = [
    "convert_inchi_to_mol",
]


def convert_inchi_to_mol(inchi: str | None) -> Mol | None:
    """Convert a structure InChI to an RDKit Mol object.

    Parameters
    ----------
    inchi : str | None
        InChI string.

    Returns
    -------
    Mol | None
        Sanitized RDKit Mol object, or ``None`` if conversion fails.
    """
    if not inchi or not isinstance(inchi, str):
        return None
    return MolFromInchi(inchi)


if __name__ == "__main__":
    inchis_to_test = ["InChI=1S/C3H8/c1-3-2/h3H2,1-2H3"]

    for inchi in inchis_to_test:
        convert_inchi_to_mol(inchi)
