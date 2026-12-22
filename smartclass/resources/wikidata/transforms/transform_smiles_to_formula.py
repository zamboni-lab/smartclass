"""Transform SMILES to chemical formula."""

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


def transform_smiles_to_formula(result: dict) -> dict | None:
    """Transform a SMILES query result into a ``P274`` formula record."""
    smiles = (
        result.get("smiles")
        or result.get("smiles_isomeric")
        or result.get("smiles_canonical")
        or ""
    )
    formula = convert_smiles_to_formula(smiles)
    if not formula:
        return None
    heuristic = (
        HEURISTIC_ISOMERIC_SMILES_QID
        if "smiles_isomeric" in result
        else HEURISTIC_SMILES_QID
    )
    return {
        "qid": strip_wikidata_prefix(result.get("structure")),
        "P274": '"' + convert_chemical_formula(formula) + '"',
        "S887": heuristic,
    }
