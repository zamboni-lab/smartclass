"""Transform canonical SMILES to tautomer-fixed canonical SMILES."""

from __future__ import annotations

from smartclass.chem.helpers.fix_inchi_tautomerization import fix_inchi_tautomerization
from smartclass.resources.wikidata.transforms._mass import strip_wikidata_prefix


def transform_smiles_c_to_smiles_c_tauto(result: dict) -> dict | None:
    """Transform a canonical SMILES ``P233`` record if tautomerization changes it."""
    s = result.get("smiles") or result.get("smiles_canonical") or ""
    if not s:
        return None
    smiles = fix_inchi_tautomerization(s, isomeric=False)
    if smiles and smiles != s:
        return {
            "qid": strip_wikidata_prefix(result.get("structure")),
            "-P233": '"' + s + '"',
            "P233": '"' + smiles + '"',
        }
    return None
