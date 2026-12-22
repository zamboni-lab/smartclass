"""Check isomeric SMILES and optionally canonicalize."""

from __future__ import annotations

import re

from smartclass.chem.conversion.convert_smiles_to_canonical_smiles import (
    convert_smiles_to_canonical_smiles,
)

__all__ = [
    "check_smiles_isomeric",
]

_ISOMERIC_SMILES_PATTERN = re.compile(
    r"^[A-Za-z0-9+\-\*=#$:().>\\[\]%]*([@/\\]|\[\d)[A-Za-z0-9+\-\*=#$:().>@/\\[\]%]*$",
)


def check_smiles_isomeric(
    smiles_isomeric: str | None,
    transform_to_canonical: bool = False,
) -> str | None:
    """Check whether a SMILES string contains stereochemical or isotopic markers.

    Parameters
    ----------
    smiles_isomeric : str | None
        Input SMILES string.
    transform_to_canonical : bool
        When ``False`` (default), returns ``None`` for valid isomeric SMILES
        and returns the input string when it lacks isomeric markers (used to
        flag invalid entries in Wikidata ``P2017``).
        When ``True``, returns the canonical non-isomeric SMILES for valid
        inputs, or ``None`` if parsing fails.

    Returns
    -------
    str | None
        Flagged non-isomeric string (when ``transform_to_canonical=False``),
        canonicalized SMILES (when ``transform_to_canonical=True``), or ``None``.
    """
    if not smiles_isomeric or not isinstance(smiles_isomeric, str):
        return None
    if "http" in smiles_isomeric:
        return None

    if transform_to_canonical:
        return convert_smiles_to_canonical_smiles(smiles_isomeric)

    if _ISOMERIC_SMILES_PATTERN.match(smiles_isomeric):
        return None
    return smiles_isomeric


if __name__ == "__main__":
    convert_smiles_to_test = ["N[C@@H](CCCNC(N)=N)C(O)=O"]

    for smiles in convert_smiles_to_test:
        check_smiles_isomeric(smiles)
