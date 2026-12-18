"""Calculate structural similarity."""

from __future__ import annotations

from rdkit.Chem import Mol, rdRascalMCES


def _default_rascal_options() -> rdRascalMCES.RascalOptions:
    opts = rdRascalMCES.RascalOptions()
    opts.returnEmptyMCES = True
    opts.similarityThreshold = -1
    opts.timeout = 0
    return opts


def calculate_structural_similarity(
    mol_1: Mol,
    mol_2: Mol,
    options: rdRascalMCES.RascalOptions | None = None,
) -> list[rdRascalMCES.RascalResult]:
    """Calculate structural similarity.

    Parameters
    ----------
    mol_1 : Mol
        Mol 1.
    mol_2 : Mol
        Mol 2.
    options : rdRascalMCES.RascalOptions | None
        Optional Rascal MCES options. Uses fresh default options when None.

    Returns
    -------
    list[rdRascalMCES.RascalResult]
        Rascal results with similarity metrics.
    """
    resolved_options = options if options is not None else _default_rascal_options()
    return rdRascalMCES.FindMCES(mol_1, mol_2, resolved_options)
