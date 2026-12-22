"""Transform smiles_i to smiles_c."""

from __future__ import annotations

from smartclass.helpers.check_smiles_isomeric import check_smiles_isomeric
from smartclass.resources.wikidata.transforms._mass import (
    HEURISTIC_ISOMERIC_SMILES_QID,
    build_heuristic_reference,
    strip_wikidata_prefix,
)


def transform_smiles_i_to_smiles_c(
    result: dict,
    *,
    include_source_value: bool = True,
) -> dict | None:
    """Transform smiles_i to smiles_c.

    Parameters
    ----------
    result : dict
        A single query result (dictionary).
    include_source_value : bool, optional
        Whether to include the heuristic source value column (``s2017``).

    Returns
    -------
    dict | None
        Transformed query result.
    """
    s = result.get("smiles_isomeric", "")
    smiles = check_smiles_isomeric(s, transform_to_canonical=True)
    if smiles:
        transformed_result = {
            "qid": strip_wikidata_prefix(result.get("structure")),
            "P233": '"' + smiles + '"',
            **build_heuristic_reference(
                HEURISTIC_ISOMERIC_SMILES_QID,
                s,
                include_source_value=include_source_value,
            ),
        }
        return transformed_result
    else:
        return None
