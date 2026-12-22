"""Validate and fix Wikidata P2067 masses derived from SMILES."""

from __future__ import annotations

from smartclass.chem.conversion.convert_mol_to_mass import convert_mol_to_mass
from smartclass.chem.conversion.convert_smiles_to_mol import convert_smiles_to_mol
from smartclass.resources.wikidata.transforms._mass import (
    HEURISTIC_ISOMERIC_SMILES_QID,
    build_replace_mass_record,
)


def transform_smiles_mass_to_smiles_mass(
    result: dict,
    tol: float = 0.001,
    *,
    exact: bool = True,
    decimals: int | None = None,
    include_qualifier: bool = True,
    protect_average_mass: bool = True,
    fix_overprecision: bool = True,
) -> dict[str, str] | None:
    """Validate and optionally replace a Wikidata ``P2067`` mass using SMILES.

    Parameters
    ----------
    result : dict
        A single query result containing ``structure``, ``smiles``, and ``mass``
        (plus optional ``unit``, ``lower``, ``upper``, and ``criterion``).
    tol : float
        Tolerance (in daltons). Default is 0.001.
    exact : bool
        If True, compare against monoisotopic exact mass. If False, compare
        against average molecular weight. Default is True.
    decimals : int | None
        Optional decimal precision override (defaults to 6 exact / 3 average).
    include_qualifier : bool
        Whether to emit ``qal1013 = Q3297559`` for monoisotopic mass updates.
    protect_average_mass : bool
        If True, do not overwrite valid average molecular weight statements when
        ``exact=True``. Default is True.
    fix_overprecision : bool
        If True, replace overprecise monoisotopic floats (more decimal places
        than ``decimals``) with cleanly rounded values. Default is True.

    Returns
    -------
    dict[str, str] | None
        QuickStatements CSV replacement row, or ``None`` if no change is needed.
    """
    mol = convert_smiles_to_mol(result.get("smiles", ""))
    if mol is None:
        return None
    exact_mass = convert_mol_to_mass(mol, exact=True, decimals=decimals)
    avg_mass = convert_mol_to_mass(
        mol,
        exact=False,
        decimals=decimals if not exact else None,
    )
    return build_replace_mass_record(
        result,
        exact_mass,
        avg_mass,
        HEURISTIC_ISOMERIC_SMILES_QID,
        tol=tol,
        exact=exact,
        decimals=decimals,
        include_qualifier=include_qualifier,
        protect_average_mass=protect_average_mass,
        fix_overprecision=fix_overprecision,
    )
