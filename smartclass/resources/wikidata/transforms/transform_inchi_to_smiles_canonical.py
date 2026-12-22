"""Transform InChI to canonical (non-isomeric) SMILES."""

from __future__ import annotations

import re

from smartclass.chem.conversion.convert_inchi_to_smiles import convert_inchi_to_smiles
from smartclass.chem.helpers.fix_inchi_tautomerization import fix_inchi_tautomerization
from smartclass.resources.wikidata.transforms._mass import (
    HEURISTIC_INCHI_QID,
    build_heuristic_reference,
    strip_wikidata_prefix,
)

_ISOMERIC_MARKER = re.compile(r"[@/\\]|\[\d")


def transform_inchi_to_smiles_canonical(
    result: dict,
    *,
    include_source_value: bool = True,
) -> dict | None:
    """Transform InChI to a canonical non-isomeric SMILES ``P233`` record."""
    inchi = result.get("inchi", "")
    smiles = convert_inchi_to_smiles(inchi)
    if not smiles:
        return None
    smiles = fix_inchi_tautomerization(smiles, isomeric=False)
    if not smiles or _ISOMERIC_MARKER.search(smiles):
        return None
    return {
        "qid": strip_wikidata_prefix(result.get("structure")),
        "P233": '"' + smiles + '"',
        **build_heuristic_reference(
            HEURISTIC_INCHI_QID,
            inchi,
            include_source_value=include_source_value,
        ),
    }
