"""Convert a structure MOLBlock to MOL."""

from __future__ import annotations

from rdkit.Chem import Mol, MolFromMolBlock

__all__ = [
    "convert_molblock_to_mol",
]


def convert_molblock_to_mol(molblock: str | None) -> Mol | None:
    """Convert a structure MOLBlock string to an RDKit Mol object.

    Parameters
    ----------
    molblock : str | None
        MOLBlock string.

    Returns
    -------
    Mol | None
        Sanitized RDKit Mol object, or ``None`` if parsing fails.
    """
    if not molblock or not isinstance(molblock, str):
        return None
    return MolFromMolBlock(molblock)


if __name__ == "__main__":
    structure_mol = """
ExampleMolecule
  RDKit          2D

  4  3  0  0  0  0  0  0  0  0999 V2000
    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    1.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    0.5000    0.8660    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0
    0.5000   -0.8660    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0
  1  2  1  0
  1  3  1  0
  1  4  1  0
M  END
"""
    result = convert_molblock_to_mol(structure_mol)
