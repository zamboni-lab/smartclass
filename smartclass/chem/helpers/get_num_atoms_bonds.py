"""Get number of atoms and bonds."""

from __future__ import annotations

from rdkit.Chem import Mol

from smartclass.exceptions import InvalidInputError

__all__ = [
    "get_num_atoms_bonds",
]


def get_num_atoms_bonds(mol: Mol) -> int:
    """Get total number of atoms and bonds in a molecule.

    Parameters
    ----------
    mol : Mol
        RDKit Mol object.

    Returns
    -------
    int
        Number of atoms plus number of bonds.

    Raises
    ------
    InvalidInputError
        If ``mol`` is ``None``.
    """
    if mol is None:
        raise InvalidInputError("mol", None, reason="Molecule must not be None")
    return mol.GetNumAtoms() + mol.GetNumBonds()
