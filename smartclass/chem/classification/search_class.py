"""Search for a single class and return the results as a list of dictionaries.

This module performs substructure matching between chemical structures and
SMARTS-based class definitions using RDKit's FilterCatalog for efficiency.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

from rdkit.Chem import FilterCatalog, SubstructMatchParameters, rdSubstructLibrary

from smartclass.chem.conversion.convert_mol_to_inchikey import convert_mol_to_inchikey
from smartclass.chem.conversion.convert_mol_to_smarts import convert_mol_to_smarts
from smartclass.chem.conversion.convert_smarts_to_mol import convert_smarts_to_mol
from smartclass.chem.helpers.enumerate_structures import enumerate_structures
from smartclass.chem.helpers.get_num_atoms_bonds import get_num_atoms_bonds
from smartclass.logging import get_logger

if TYPE_CHECKING:
    from collections.abc import Iterable

    from rdkit.Chem import Mol

__all__ = [
    "build_filter_catalog",
    "search_class",
]

logger = get_logger(__name__)


def build_filter_catalog(
    class_id: str,
    class_structures: list[str],
) -> tuple[FilterCatalog.FilterCatalog, list[tuple[str, Mol]]]:
    """Build a FilterCatalog from SMARTS patterns.

    Pre-builds the catalog and enumerated patterns for reuse across
    multiple structure queries.

    Parameters
    ----------
    class_id : str
        Identifier for the chemical class.
    class_structures : list[str]
        SMARTS patterns defining the class.

    Returns
    -------
    tuple[FilterCatalog.FilterCatalog, list[tuple[str, Mol]]]
        Filter catalog together with ``(original_smarts, compiled_pattern)`` entries.
    """
    catalog = FilterCatalog.FilterCatalog()
    pattern_info: list[tuple[str, Mol]] = []

    for smarts_idx, class_smarts in enumerate(class_structures):
        smarts_mol = convert_smarts_to_mol(class_smarts)
        if smarts_mol is None:
            logger.debug(f"Failed to parse SMARTS: {class_smarts}")
            continue

        enumerated_patterns = enumerate_structures(mol=smarts_mol)

        for enum_idx, pattern in enumerate(enumerated_patterns):
            entry_name = f"{class_id}_{smarts_idx}_{enum_idx}"
            catalog.AddEntry(
                FilterCatalog.FilterCatalogEntry(
                    name=entry_name,
                    matcher=FilterCatalog.SmartsMatcher(pattern),
                ),
            )
            pattern_info.append((class_smarts, pattern))

    return catalog, pattern_info


def _find_matching_pattern(
    structure: Mol,
    pattern_info: list[tuple[str, Mol]],
    params: SubstructMatchParameters | None,
) -> tuple[str, Mol] | None:
    """Return the largest matching class pattern (by atoms + bonds) for a structure."""
    best_match: tuple[str, Mol] | None = None
    best_ab = -1

    for class_smarts, pattern in pattern_info:
        if params is None:
            is_match = structure.HasSubstructMatch(pattern)
        else:
            is_match = structure.HasSubstructMatch(pattern, params=params)
        if is_match:
            pattern_ab = pattern.GetNumAtoms() + pattern.GetNumBonds()
            if pattern_ab > best_ab:
                best_ab = pattern_ab
                best_match = (class_smarts, pattern)
    return best_match


def _iter_structures(
    structures: list[Mol] | rdSubstructLibrary.SubstructLibrary,
) -> Iterable[Mol]:
    """Yield RDKit Mol objects from a list or SubstructLibrary."""
    if isinstance(structures, rdSubstructLibrary.SubstructLibrary):
        for idx in range(len(structures)):
            mol = structures.GetMol(idx)
            if mol is not None:
                yield mol
    else:
        for mol in structures:
            if mol is not None:
                yield mol


def _can_use_filter_catalog(params: SubstructMatchParameters | None) -> bool:
    """Return True when RDKit's FilterCatalog matches the requested match semantics."""
    if params is None:
        return True
    return not params.useGenericMatchers and not params.useChirality


def search_class(
    class_dict: dict[str, list[str]],
    structures: list[Mol] | rdSubstructLibrary.SubstructLibrary,
    params: SubstructMatchParameters | None = None,
    structure_cache: dict[int, dict[str, str | int]] | None = None,
) -> list[dict[str, str | int]]:
    """Search for classes and return matching records as dictionaries.

    Parameters
    ----------
    class_dict : dict[str, list[str]]
        Mapping of class IDs to lists of SMARTS patterns.
    structures : list[Mol] | rdSubstructLibrary.SubstructLibrary
        Structures to classify.
    params : SubstructMatchParameters | None
        Optional RDKit substructure match parameters. Default is None.
    structure_cache : dict[int, dict[str, str | int]] | None
        Optional cache mapping ``id(mol)`` to precomputed structure metadata.

    Returns
    -------
    list[dict[str, str | int]]
        Match dictionaries with ``class_id``, ``class_structure``,
        ``structure_inchikey``, ``structure_smarts``, ``structure_ab``,
        and ``matched_ab``.
    """
    results: list[dict[str, str | int]] = []
    cache: dict[int, dict[str, str | int]] = (
        structure_cache if structure_cache is not None else {}
    )
    use_catalog = _can_use_filter_catalog(params)

    for class_id, class_structures in class_dict.items():
        catalog, pattern_info = build_filter_catalog(class_id, class_structures)

        if not pattern_info:
            logger.debug(f"No valid patterns for class {class_id}")
            continue

        for structure in _iter_structures(structures):
            if use_catalog and not catalog.HasMatch(structure):
                continue

            matched = _find_matching_pattern(structure, pattern_info, params)
            if matched is None:
                continue

            class_smarts, pattern = matched
            structure_id = id(structure)
            if structure_id not in cache:
                cache[structure_id] = {
                    "structure_inchikey": convert_mol_to_inchikey(structure) or "",
                    "structure_smarts": convert_mol_to_smarts(structure) or "",
                    "structure_ab": get_num_atoms_bonds(structure),
                }

            cached = cache[structure_id]
            results.append({
                "class_id": class_id,
                "class_structure": class_smarts,
                "structure_inchikey": cached["structure_inchikey"],
                "structure_smarts": cached["structure_smarts"],
                "structure_ab": cached["structure_ab"],
                "matched_ab": pattern.GetNumAtoms() + pattern.GetNumBonds(),
            })

    return results
