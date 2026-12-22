"""Transform isomeric SMILES to tautomer-fixed isomeric SMILES."""

from __future__ import annotations

from smartclass.chem.helpers.fix_inchi_tautomerization import fix_inchi_tautomerization
from smartclass.resources.wikidata.transforms._mass import strip_wikidata_prefix


def transform_smiles_i_to_smiles_i_tauto(result: dict) -> dict | None:
    """Transform an isomeric SMILES ``P2017`` record if tautomerization changes it."""
    s = result.get("smiles") or result.get("smiles_isomeric") or ""
    if not s:
        return None
    smiles = fix_inchi_tautomerization(s, isomeric=True)
    if smiles and smiles != s:
        return {
            "qid": strip_wikidata_prefix(result.get("structure")),
            "-P2017": '"' + s + '"',
            "P2017": '"' + smiles + '"',
            # "S887": "Q123282952",
        }
    return None
