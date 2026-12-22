"""Transform SMILES to chemical formula."""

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


def transform_smiles_to_formula(
    result: dict,
    *,
    include_source_value: bool = True,
) -> dict | None:
    """Transform a SMILES query result into a ``P274`` formula record."""
    smiles, heuristic = extract_smiles_input(result)
    formula = convert_smiles_to_formula(smiles)
    if not formula:
        return None
    return {
        "qid": strip_wikidata_prefix(result.get("structure")),
        "P274": '"' + convert_chemical_formula(formula) + '"',
        **build_heuristic_reference(
            heuristic,
            smiles,
            include_source_value=include_source_value,
        ),
    }
