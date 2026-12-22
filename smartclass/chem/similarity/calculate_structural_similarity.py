"""Calculate structural similarity."""

from __future__ import annotations

from rdkit.Chem import Mol, rdRascalMCES

from smartclass.config import get_config
from smartclass.exceptions import InvalidInputError

__all__ = [
    "calculate_structural_similarity",
]


def _default_rascal_options() -> rdRascalMCES.RascalOptions:
    opts = rdRascalMCES.RascalOptions()
    opts.returnEmptyMCES = True
    opts.similarityThreshold = 0.0
    opts.timeout = get_config().mcs_timeout
    return opts


def calculate_structural_similarity(
    mol_1: Mol,
    mol_2: Mol,
    options: rdRascalMCES.RascalOptions | None = None,
) -> list[rdRascalMCES.RascalResult]:
    """Calculate structural similarity using RDKit's Rascal MCES.

    Parameters
    ----------
    mol_1 : Mol
        First RDKit Mol object.
    mol_2 : Mol
        Second RDKit Mol object.
    options : rdRascalMCES.RascalOptions | None
        Optional Rascal MCES options. Uses fresh default options when None.

    Returns
    -------
    list[rdRascalMCES.RascalResult]
        Rascal results with similarity metrics.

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
    resolved_options = options if options is not None else _default_rascal_options()
    return rdRascalMCES.FindMCES(mol_1, mol_2, resolved_options)
