"""Transform malformed chemical formula to normalized Unicode formula."""

from __future__ import annotations

from smartclass.chem.conversion.convert_smiles_to_formula import (
    convert_smiles_to_formula,
)
from smartclass.helpers.convert_chemical_formula import convert_chemical_formula
from smartclass.resources.wikidata.transforms._mass import (
    HEURISTIC_ISOMERIC_SMILES_QID,
    HEURISTIC_SMILES_QID,
    strip_wikidata_prefix,
)


def transform_formula_to_formula(result: dict) -> dict | None:
    """Replace a malformed ``P274`` formula when the normalized formula differs."""
    formula = result.get("formula", "")
    smiles = (
        result.get("smiles")
        or result.get("smiles_isomeric")
        or result.get("smiles_canonical")
        or ""
    )
    nf = convert_smiles_to_formula(smiles)
    new_formula = convert_chemical_formula(nf) if nf else None
    heuristic = (
        HEURISTIC_ISOMERIC_SMILES_QID
        if "smiles_isomeric" in result
        else HEURISTIC_SMILES_QID
    )

    if formula and new_formula and formula != new_formula:
        return {
            "qid": strip_wikidata_prefix(result.get("structure")),
            "-P274": '"' + formula + '"',
            "P274": '"' + new_formula + '"',
            "S887": heuristic,
        }
    return None
