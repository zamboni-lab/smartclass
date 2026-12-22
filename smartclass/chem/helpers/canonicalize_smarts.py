"""Canonicalize SMARTS."""

from __future__ import annotations

from typing import cast

from rdcanon import canon_smarts

from smartclass.logging import get_logger

__all__ = [
    "canonicalize_smarts",
]

logger = get_logger(__name__)


def canonicalize_smarts(smarts: str, return_mapping: bool = False) -> str | None:
    """Canonicalize a SMARTS string.

    Parameters
    ----------
    smarts : str
        SMARTS string to canonicalize.
    return_mapping : bool
        If True, embed inline atom-map numbers in the returned SMARTS string.
        Default is False.

    Returns
    -------
    str | None
        Canonical SMARTS string (with inline atom-map numbers if requested),
        or ``None`` on failure.
    """
    try:
        return cast(str | None, canon_smarts(smarts, return_mapping))
    except Exception:
        logger.exception(f"Error canonicalizing SMARTS: {smarts}")
        return None


if __name__ == "__main__":
    test_smarts = [
        "[$([NX3H,NX4H2+]),$([NX3](C)(C)(C))]1[CX4H]([CH2][CH2][CH2]1)[CX3](=[OX1])[OX2H,OX1-,N]",
        "[$([NX3H2,NX4H3+]),$([NX3H](C)(C))][CX4H]([*])[CX3](=[OX1])[OX2H,OX1-,N]",
        "[CX3](=O)[OX1H0-,OX2H1]",
        "[CX3](=[OX1])[OX2][CX3](=[OX1])",
        "[N&H2&+0:4]-[C&H1&+0:2](-[C&H2&+0:8])-[O&H1&+0:3]",
        "INVALID_SMARTS",
    ]

    for smarts in test_smarts:
        logger.info("Original: %s", smarts)
        logger.info("Canonical: %s", canonicalize_smarts(smarts))
        logger.info(
            "Canonical with mapping: %s",
            canonicalize_smarts(smarts, return_mapping=True),
        )
