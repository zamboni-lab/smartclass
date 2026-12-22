"""Transform SMILES to InChI."""

from __future__ import annotations

from smartclass.chem.conversion.convert_smiles_to_inchi import convert_smiles_to_inchi
from smartclass.resources.wikidata.transforms._mass import (
    HEURISTIC_ISOMERIC_SMILES_QID,
    HEURISTIC_SMILES_QID,
    strip_wikidata_prefix,
)


def transform_smiles_to_inchi(result: dict) -> dict | None:
    """Transform a SMILES query result into a ``P234`` InChI record."""
    smiles = (
        result.get("smiles")
        or result.get("smiles_isomeric")
        or result.get("smiles_canonical")
        or ""
    )
    inchi = convert_smiles_to_inchi(smiles)
    inchi_wd = result.get("inchi")
    heuristic = (
        HEURISTIC_ISOMERIC_SMILES_QID
        if "smiles_isomeric" in result
        else HEURISTIC_SMILES_QID
    )
    if not inchi or len(inchi) >= 1500:
        return None

    qid = strip_wikidata_prefix(result.get("structure"))
    if inchi_wd is None:
        return {
            "qid": qid,
            "P234": '"' + inchi + '"',
            "S887": heuristic,
        }
    if inchi != inchi_wd:
        return {
            "qid": qid,
            "P234": '"' + inchi + '"',
            "S887": heuristic,
            "-P234": '"' + inchi_wd + '"',
        }
    return None
