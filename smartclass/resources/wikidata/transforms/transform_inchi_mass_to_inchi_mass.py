"""Validate and fix Wikidata P2067 masses derived from InChI."""

from __future__ import annotations

from smartclass.chem.conversion.convert_inchi_to_mol import convert_inchi_to_mol
from smartclass.chem.conversion.convert_mol_to_mass import convert_mol_to_mass
from smartclass.resources.wikidata.transforms._mass import (
    HEURISTIC_INCHI_QID,
    build_replace_mass_record,
)


def transform_inchi_mass_to_inchi_mass(
    result: dict,
    tol: float = 0.001,
    *,
    exact: bool = True,
    decimals: int | None = None,
    include_qualifier: bool = True,
    protect_average_mass: bool = True,
    fix_overprecision: bool = True,
    include_source_value: bool = True,
) -> dict[str, str] | None:
    """Validate and optionally replace a Wikidata ``P2067`` mass using InChI.

    Parameters
    ----------
    result : dict
        A single query result containing ``structure``, ``inchi``, and ``mass``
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
    include_source_value : bool
        Whether to emit ``s234`` alongside ``S887``. Default is True.

    Returns
    -------
    dict[str, str] | None
        QuickStatements CSV replacement row, or ``None`` if no change is needed.
    """
    inchi = result.get("inchi", "")
    mol = convert_inchi_to_mol(inchi)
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
        HEURISTIC_INCHI_QID,
        tol=tol,
        exact=exact,
        decimals=decimals,
        include_qualifier=include_qualifier,
        protect_average_mass=protect_average_mass,
        fix_overprecision=fix_overprecision,
        source_value=inchi,
        include_source_value=include_source_value,
    )
