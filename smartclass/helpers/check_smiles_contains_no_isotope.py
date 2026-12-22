"""Checks if SMILES contains no isotope."""

from __future__ import annotations

import re

__all__ = [
    "check_smiles_contains_no_isotope",
]


def check_smiles_contains_no_isotope(smiles: str | None) -> bool:
    """Return True if a SMILES string contains no explicit isotopic atoms.

    Parameters
    ----------
    smiles : str | None
        SMILES string to check.

    Returns
    -------
    bool
        ``True`` if no isotopic mass prefix (such as ``[13C]`` or ``[2H]``)
        is present, ``False`` otherwise (or if ``smiles`` is empty/None).
    """
    if not smiles or not isinstance(smiles, str):
        return False
    return not re.search(r"\[\d+", smiles)
