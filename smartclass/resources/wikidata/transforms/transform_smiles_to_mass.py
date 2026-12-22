"""Transform SMILES to molecular mass QuickStatements records."""

from __future__ import annotations

from smartclass.chem.conversion.convert_smiles_to_mass import convert_smiles_to_mass
from smartclass.resources.wikidata.transforms._mass import (
    build_add_mass_record,
    extract_smiles_input,
    strip_wikidata_prefix,
)


def transform_smiles_to_mass(
    result: dict,
    *,
    exact: bool = True,
    decimals: int | None = None,
    include_qualifier: bool = True,
    include_source_value: bool = True,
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
    include_source_value : bool
        Whether to emit the source key (``s233``/``s2017``) alongside ``S887``.

    Returns
    -------
    dict[str, str] | None
        Transformed QuickStatements CSV row, or ``None`` if parsing fails.
    """
    smiles, heuristic_qid = extract_smiles_input(result)
    mass = convert_smiles_to_mass(smiles, exact=exact, decimals=decimals)
    return build_add_mass_record(
        strip_wikidata_prefix(result.get("structure")),
        mass,
        heuristic_qid,
        exact=exact,
        decimals=decimals,
        include_qualifier=include_qualifier,
        source_value=smiles,
        include_source_value=include_source_value,
    )


def transform_smiles_to_average_mass(
    result: dict,
    *,
    decimals: int | None = None,
    include_source_value: bool = True,
) -> dict[str, str] | None:
    """Transform a SMILES query result into an average molecular weight ``P2067`` record.

    Parameters
    ----------
    result : dict
        A single query result containing ``structure`` and ``smiles``.
    decimals : int | None
        Optional decimal precision override (defaults to 3).
    include_source_value : bool
        Whether to emit the source key (``s233``/``s2017``) alongside ``S887``.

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
        include_source_value=include_source_value,
    )
