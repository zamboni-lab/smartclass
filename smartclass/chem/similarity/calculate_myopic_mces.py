"""Calculate myopic MCES."""

from __future__ import annotations

from typing import cast

from smartclass.chem.conversion.convert_smiles_to_mol import convert_smiles_to_mol
from smartclass.exceptions import InvalidInputError

__all__ = [
    "calculate_myopic_mces",
]


def calculate_myopic_mces(
    s_1: str,
    s_2: str,
    threshold: int = -1,
    solver: str = "COIN_CMD",
) -> tuple[int, float, float, int]:
    """Calculate myopic MCES distance between two SMILES strings.

    Parameters
    ----------
    s_1 : str
        First SMILES string.
    s_2 : str
        Second SMILES string.
    threshold : int
        Threshold for the MCES calculation. Default is -1.
    solver : str
        PuLP solver name passed to ``myopic_mces.MCES``. Default is ``"COIN_CMD"``.

    Returns
    -------
    tuple[int, float, float, int]
        Tuple of ``(Index, Distance, Time, Distance Type)``. Distance Type values:
        - 1: Exact Distance
        - 2: Lower bound (distance above threshold)
        - 4: Lower bound (second bound used)

    Raises
    ------
    InvalidInputError
        If either SMILES string cannot be parsed.
    """
    if convert_smiles_to_mol(s_1) is None:
        raise InvalidInputError("s_1", s_1, reason="Invalid SMILES string")
    if convert_smiles_to_mol(s_2) is None:
        raise InvalidInputError("s_2", s_2, reason="Invalid SMILES string")

    from myopic_mces.myopic_mces import MCES

    return cast(
        "tuple[int, float, float, int]",
        MCES(smiles1=s_1, smiles2=s_2, threshold=threshold, i=0, solver=solver),
    )
