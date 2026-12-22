"""Get number of matched atoms and bonds."""

from __future__ import annotations

from rdkit.Chem import Mol, rdFMCS

from smartclass.config import get_config
from smartclass.exceptions import InvalidInputError

__all__ = [
    "get_num_matched_atoms_bonds",
]


def get_num_matched_atoms_bonds(
    mol_1: Mol,
    mol_2: Mol,
    timeout: int | None = None,
) -> int:
    """Get number of matched atoms and bonds via topology-only MCS.

    Parameters
    ----------
    mol_1 : Mol
        First RDKit Mol object.
    mol_2 : Mol
        Second RDKit Mol object.
    timeout : int | None
        Maximum search time in seconds. Uses ``get_config().mcs_timeout`` when None.

    Returns
    -------
    int
        Number of matched atoms plus matched bonds.

    Raises
    ------
    InvalidInputError
        If either molecule is ``None``.
    """
    if mol_1 is None or mol_2 is None:
        raise InvalidInputError(
            "mol_1/mol_2",
            None,
            reason="Molecules must not be None",
        )
    resolved_timeout = timeout if timeout is not None else get_config().mcs_timeout
    mcs = rdFMCS.FindMCS(
        [mol_1, mol_2],
        atomCompare=rdFMCS.AtomCompare.CompareAny,
        bondCompare=rdFMCS.BondCompare.CompareAny,
        timeout=resolved_timeout,
    )
    return mcs.numAtoms + mcs.numBonds
