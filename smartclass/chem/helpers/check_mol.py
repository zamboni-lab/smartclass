"""Check MOL validity."""

from __future__ import annotations

from rdkit.Chem import KekulizeException, Mol, SanitizeMol

__all__ = [
    "check_mol",
]


def check_mol(mol: Mol | None) -> tuple[Mol | None, list[str]]:
    """Perform chemical validity checks on an RDKit Mol object.

    Parameters
    ----------
    mol : Mol | None
        Molecule object.

    Returns
    -------
    tuple[Mol | None, list[str]]
        Tuple of ``(mol, list of error strings)``.
    """
    if mol is None:
        return None, ["Molecule is None"]

    errors: list[str] = []

    try:
        SanitizeMol(mol)
    except KekulizeException as e:
        errors.append(f"Kekulization error: {e}")
    except ValueError as e:
        # All other RDKit sanitization failures (valence, aromaticity, ...)
        # derive from ValueError.
        errors.append(f"Sanitization error: {e}")

    return mol, errors
