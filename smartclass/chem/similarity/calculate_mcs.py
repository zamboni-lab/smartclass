"""Calculate Maximum Common Substructure (MCS) for molecules."""

from __future__ import annotations

from rdkit.Chem import rdFMCS

from smartclass.config import get_config
from smartclass.exceptions import InvalidInputError

__all__ = [
    "calculate_mcs",
]


def calculate_mcs(
    mols: list,
    threshold: float | None = None,
    ring_matches_ring_only: bool = False,
    timeout: int | None = None,
) -> rdFMCS.MCSResult:
    """Calculate Maximum Common Substructure (MCS) for a list of molecules.

    Uses RDKit's FindMCS algorithm with flexible atom and bond matching.

    Parameters
    ----------
    mols : list
        At least two RDKit Mol objects.
    threshold : float | None
        Minimum fraction of molecules that must match. Uses config default when None.
    ring_matches_ring_only : bool
        If True, ring atoms only match ring atoms. Default is False.
    timeout : int | None
        Search timeout in seconds. Uses config default when None.

    Returns
    -------
    rdFMCS.MCSResult
        MCS result object containing the common substructure.

    Raises
    ------
    InvalidInputError
        If fewer than two molecules are provided.
    """
    if len(mols) < 2:
        raise InvalidInputError(
            "mols",
            len(mols),
            reason="At least 2 molecules are required for MCS calculation",
        )

    config = get_config()
    threshold = threshold if threshold is not None else config.mcs_threshold
    timeout = timeout if timeout is not None else config.mcs_timeout

    return rdFMCS.FindMCS(
        mols=mols,
        threshold=threshold,
        ringMatchesRingOnly=ring_matches_ring_only,
        timeout=timeout,
        atomCompare=rdFMCS.AtomCompare.CompareAny,
        bondCompare=rdFMCS.BondCompare.CompareAny,
    )
