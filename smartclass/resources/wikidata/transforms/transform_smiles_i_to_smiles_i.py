"""Transform isomeric SMILES to flag non-isomeric entries."""

from __future__ import annotations

from smartclass.helpers.check_smiles_isomeric import check_smiles_isomeric
from smartclass.resources.wikidata.transforms._mass import strip_wikidata_prefix


def transform_smiles_i_to_smiles_i(result: dict) -> dict | None:
    """Flag ``P2017`` entries lacking stereochemical/isotopic markers for removal."""
    s = result.get("smiles") or result.get("smiles_isomeric") or ""
    smiles = check_smiles_isomeric(s)
    if smiles:
        return {
            "qid": strip_wikidata_prefix(result.get("structure")),
            "-P2017": '"' + smiles + '"',
        }
    return None
