"""Transform InChI to molecular mass QuickStatements records."""

from __future__ import annotations

from smartclass.chem.conversion.convert_inchi_to_mass import convert_inchi_to_mass
from smartclass.resources.wikidata.transforms._mass import (
    HEURISTIC_INCHI_QID,
    build_add_mass_record,
    strip_wikidata_prefix,
)


def transform_inchi_to_mass(
    result: dict,
    *,
    exact: bool = True,
    decimals: int | None = None,
    include_qualifier: bool = True,
    include_source_value: bool = True,
) -> dict[str, str] | None:
    """Transform an InChI query result into a ``P2067`` mass QuickStatements record.

    Parameters
    ----------
    result : dict
        A single query result containing ``structure`` and ``inchi``.
    exact : bool
        If True, emit monoisotopic exact mass (6 decimals) qualified with
        ``P1013 = Q3297559`` by default. If False, emit average molecular weight
        (3 decimals). Default is True.
    decimals : int | None
        Optional decimal precision override.
    include_qualifier : bool
        Whether to emit ``qal1013 = Q3297559`` for exact mass. Default is True.
    include_source_value : bool
        Whether to emit ``s234`` alongside ``S887``. Default is True.

    Returns
    -------
    dict[str, str] | None
        Transformed QuickStatements CSV row, or ``None`` if parsing fails.
    """
    inchi = result.get("inchi", "")
    mass = convert_inchi_to_mass(
        inchi,
        exact=exact,
        decimals=decimals,
    )
    return build_add_mass_record(
        strip_wikidata_prefix(result.get("structure")),
        mass,
        HEURISTIC_INCHI_QID,
        exact=exact,
        decimals=decimals,
        include_qualifier=include_qualifier,
        source_value=inchi,
        include_source_value=include_source_value,
    )


def transform_inchi_to_average_mass(
    result: dict,
    *,
    decimals: int | None = None,
    include_source_value: bool = True,
) -> dict[str, str] | None:
    """Transform an InChI query result into an average molecular weight ``P2067`` record.

    Parameters
    ----------
    result : dict
        A single query result containing ``structure`` and ``inchi``.
    decimals : int | None
        Optional decimal precision override (defaults to 3).
    include_source_value : bool
        Whether to emit ``s234`` alongside ``S887``. Default is True.

    Returns
    -------
    dict[str, str] | None
        Transformed QuickStatements CSV row, or ``None`` if parsing fails.
    """
    return transform_inchi_to_mass(
        result,
        exact=False,
        decimals=decimals,
        include_qualifier=False,
        include_source_value=include_source_value,
    )
