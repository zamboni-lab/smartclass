"""Convert a structure MOL to monoisotopic exact mass or average molecular weight."""

from __future__ import annotations

from rdkit.Chem import Mol
from rdkit.Chem.Descriptors import MolWt  # type: ignore[reportAttributeAccessIssue]
from rdkit.Chem.rdMolDescriptors import CalcExactMolWt

__all__ = [
    "DEFAULT_AVERAGE_DECIMALS",
    "DEFAULT_MONOISOTOPIC_DECIMALS",
    "convert_mol_to_mass",
    "format_mass",
]

DEFAULT_MONOISOTOPIC_DECIMALS = 6
DEFAULT_AVERAGE_DECIMALS = 3


def format_mass(
    mass: float,
    decimals: int = DEFAULT_MONOISOTOPIC_DECIMALS,
) -> str:
    """Format a molecular mass without IEEE-754 noise or trailing zeros.

    Parameters
    ----------
    mass : float
        Mass value in daltons.
    decimals : int
        Maximum number of decimal places to keep. Default is 6.

    Returns
    -------
    str
        Formatted decimal string with insignificant trailing zeros stripped.

    Raises
    ------
    ValueError
        If ``decimals`` is negative.
    """
    if decimals < 0:
        raise ValueError(f"decimals must be non-negative, got {decimals}")
    rounded = round(float(mass), decimals)
    if rounded == 0:
        return "0"
    formatted = f"{rounded:.{decimals}f}"
    if "." in formatted:
        formatted = formatted.rstrip("0").rstrip(".")
    return formatted


def convert_mol_to_mass(
    mol: Mol | None,
    *,
    exact: bool = True,
    decimals: int | None = None,
) -> float | None:
    """Convert an RDKit Mol to monoisotopic exact mass or average molecular weight.

    Parameters
    ----------
    mol : Mol | None
        RDKit molecule object.
    exact : bool
        If True, compute monoisotopic exact mass (``CalcExactMolWt``).
        If False, compute average molecular weight (``MolWt``). Default is True.
    decimals : int | None
        Decimal places to round the result to. Defaults to 6 for monoisotopic
        exact mass and 3 for average molecular weight (matching RDKit's
        periodic table atomic-weight precision).

    Returns
    -------
    float | None
        Rounded mass in daltons, or ``None`` if ``mol`` is ``None`` or contains
        undefined (``*``) atoms.

    Raises
    ------
    ValueError
        If ``decimals`` is negative.
    """
    if mol is None or any(atom.GetAtomicNum() == 0 for atom in mol.GetAtoms()):
        return None
    resolved_decimals = (
        decimals
        if decimals is not None
        else (DEFAULT_MONOISOTOPIC_DECIMALS if exact else DEFAULT_AVERAGE_DECIMALS)
    )
    if resolved_decimals < 0:
        raise ValueError(f"decimals must be non-negative, got {resolved_decimals}")
    raw_mass = CalcExactMolWt(mol) if exact else MolWt(mol)
    return round(float(raw_mass), resolved_decimals)
