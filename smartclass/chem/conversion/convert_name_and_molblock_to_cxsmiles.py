"""Convert a name and a structure MOLBLOCK to CXSMILES."""

from __future__ import annotations

from smartclass.chem.conversion.convert_mol_to_cxsmiles import convert_mol_to_cxsmiles
from smartclass.chem.conversion.convert_molblock_to_mol import convert_molblock_to_mol
from smartclass.logging import get_logger

__all__ = [
    "convert_name_and_molblock_to_cxsmiles",
]

logger = get_logger(__name__)


def convert_name_and_molblock_to_cxsmiles(
    args: tuple[str, str],
) -> tuple[str, str | None]:
    """Convert a name and a structure MOLBLOCK to CXSMILES.

    Parameters
    ----------
    args : tuple[str, str]
        Tuple of (structure name, MOL block).

    Returns
    -------
    tuple[str, str | None]
        Tuple of (structure name, CXSMILES representation) where the CXSMILES
        is ``None`` if the MOL block could not be parsed.
    """
    structure_name, structure_mol = args
    structure = convert_molblock_to_mol(structure_mol)

    if structure is not None:
        cxsmiles = convert_mol_to_cxsmiles(structure)
    else:
        logger.warning(f"Warning: {structure_name} could not be parsed.")
        cxsmiles = None

    return structure_name, cxsmiles


if __name__ == "__main__":
    structure_name = "Example structure"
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
    result = convert_name_and_molblock_to_cxsmiles((structure_name, structure_mol))
