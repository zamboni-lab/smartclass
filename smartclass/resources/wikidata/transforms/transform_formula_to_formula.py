"""Transform malformed chemical formula to normalized Unicode formula."""

from __future__ import annotations

from smartclass.chem.conversion.convert_smiles_to_formula import (
    convert_smiles_to_formula,
)
from smartclass.helpers.convert_chemical_formula import convert_chemical_formula
from smartclass.resources.wikidata.transforms._mass import (
    build_heuristic_reference,
    extract_smiles_input,
    strip_wikidata_prefix,
)


def transform_formula_to_formula(
    result: dict,
    *,
    include_source_value: bool = True,
) -> dict | None:
    """Replace a malformed ``P274`` formula when the normalized formula differs."""
    formula = result.get("formula", "")
    smiles, heuristic = extract_smiles_input(result)
    nf = convert_smiles_to_formula(smiles)
    new_formula = convert_chemical_formula(nf) if nf else None

    if formula and new_formula and formula != new_formula:
        return {
            "qid": strip_wikidata_prefix(result.get("structure")),
            "-P274": '"' + formula + '"',
            "P274": '"' + new_formula + '"',
            **build_heuristic_reference(
                heuristic,
                smiles,
                include_source_value=include_source_value,
            ),
        }
    return None
