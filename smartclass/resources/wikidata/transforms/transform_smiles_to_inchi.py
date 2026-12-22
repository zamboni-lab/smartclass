"""Transform SMILES to InChI."""

from __future__ import annotations

from smartclass.chem.conversion.convert_smiles_to_inchi import convert_smiles_to_inchi
from smartclass.resources.wikidata.transforms._mass import (
    build_heuristic_reference,
    extract_smiles_input,
    strip_wikidata_prefix,
)


def transform_smiles_to_inchi(
    result: dict,
    *,
    include_source_value: bool = True,
) -> dict | None:
    """Transform a SMILES query result into a ``P234`` InChI record."""
    smiles, heuristic = extract_smiles_input(result)
    inchi = convert_smiles_to_inchi(smiles)
    inchi_wd = result.get("inchi")
    if not inchi or len(inchi) >= 1500:
        return None

    qid = strip_wikidata_prefix(result.get("structure"))
    ref = build_heuristic_reference(
        heuristic,
        smiles,
        include_source_value=include_source_value,
    )
    if inchi_wd is None:
        return {
            "qid": qid,
            "P234": '"' + inchi + '"',
            **ref,
        }
    if inchi != inchi_wd:
        return {
            "qid": qid,
            "P234": '"' + inchi + '"',
            **ref,
            "-P234": '"' + inchi_wd + '"',
        }
    return None
