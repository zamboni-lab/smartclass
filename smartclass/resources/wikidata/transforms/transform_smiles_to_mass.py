"""Transform SMILES to molecular mass QuickStatements records."""

from __future__ import annotations

from smartclass.chem.conversion.convert_smiles_to_mass import convert_smiles_to_mass
from smartclass.resources.wikidata.transforms._mass import (
    HEURISTIC_ISOMERIC_SMILES_QID,
    HEURISTIC_SMILES_QID,
    build_add_mass_record,
    strip_wikidata_prefix,
)


def transform_smiles_to_mass(
    result: dict,
    *,
    exact: bool = True,
    decimals: int | None = None,
    include_qualifier: bool = True,
) -> dict[str, str] | None:
    """Transform a SMILES query result into a ``P2067`` mass QuickStatements record.

    Parameters
    ----------
    result : dict
        A single query result containing ``structure`` and ``smiles``
        (or ``smiles_isomeric`` / ``smiles_canonical``).
    exact : bool
        If True, emit monoisotopic exact mass (6 decimals) qualified with
        ``P1013 = Q3297559`` by default. If False, emit average molecular weight
        (3 decimals). Default is True.
    decimals : int | None
        Optional decimal precision override.
    include_qualifier : bool
        Whether to emit ``qal1013 = Q3297559`` for exact mass. Default is True.

    Returns
    -------
    dict[str, str] | None
        Transformed QuickStatements CSV row, or ``None`` if parsing fails.
    """
    smiles = (
        result.get("smiles")
        or result.get("smiles_isomeric")
        or result.get("smiles_canonical")
        or ""
    )
    heuristic_qid = (
        HEURISTIC_ISOMERIC_SMILES_QID
        if "smiles_isomeric" in result
        else HEURISTIC_SMILES_QID
    )
    mass = convert_smiles_to_mass(smiles, exact=exact, decimals=decimals)
    return build_add_mass_record(
        strip_wikidata_prefix(result.get("structure")),
        mass,
        heuristic_qid,
        exact=exact,
        decimals=decimals,
        include_qualifier=include_qualifier,
    )


def transform_smiles_to_average_mass(
    result: dict,
    *,
    decimals: int | None = None,
) -> dict[str, str] | None:
    """Transform a SMILES query result into an average molecular weight ``P2067`` record.

    Parameters
    ----------
    result : dict
        A single query result containing ``structure`` and ``smiles``.
    decimals : int | None
        Optional decimal precision override (defaults to 3).

    Returns
    -------
    dict[str, str] | None
        Transformed QuickStatements CSV row, or ``None`` if parsing fails.
    """
    return transform_smiles_to_mass(
        result,
        exact=False,
        decimals=decimals,
        include_qualifier=False,
    )
