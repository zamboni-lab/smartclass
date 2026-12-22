"""Transform InChI to InChIKey."""

from __future__ import annotations

from smartclass.chem.conversion.convert_inchi_to_inchikey import (
    convert_inchi_to_inchikey,
)
from smartclass.resources.wikidata.transforms._mass import (
    HEURISTIC_INCHI_QID,
    build_heuristic_reference,
    strip_wikidata_prefix,
)


def transform_inchi_to_inchikey(
    result: dict,
    *,
    include_source_value: bool = True,
) -> dict | None:
    """Transform InChI to InChIKey.

    Parameters
    ----------
    result : dict
        A single query result (dictionary).
    include_source_value : bool, optional
        Whether to include the heuristic source value column (``s234``).

    Returns
    -------
    dict | None
        Transformed query result.
    """
    inchi = result.get("inchi", "")
    inchikey = convert_inchi_to_inchikey(inchi)
    if inchikey:
        transformed_result = {
            "qid": strip_wikidata_prefix(result.get("structure")),
            "P235": '"' + inchikey + '"',
            **build_heuristic_reference(
                HEURISTIC_INCHI_QID,
                inchi,
                include_source_value=include_source_value,
            ),
        }
        return transformed_result
    else:
        return None
