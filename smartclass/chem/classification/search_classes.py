"""Substructure search for chemical classes.

This module provides the main classification functionality for smartclass,
matching chemical structures against SMARTS-based chemical class definitions.
"""

from __future__ import annotations

from pathlib import Path
from typing import TYPE_CHECKING

from rdkit.Chem import SubstructMatchParameters

from smartclass.chem.classification.bfs_search_classes_generator import (
    tqdm_bfs_search_classes_generator,
)
from smartclass.chem.conversion.convert_smiles_to_mol import convert_smiles_to_mol
from smartclass.config import get_config
from smartclass.exceptions import InvalidInputError
from smartclass.io import (
    export_results,
    load_external_classes_file,
    load_pkg_chemical_hierarchy,
    load_pkg_classes,
    load_smiles,
)
from smartclass.logging import get_logger
from smartclass.resources.chembl import load_latest_chembl

if TYPE_CHECKING:
    from collections.abc import Iterable

    from rdkit.Chem import Mol, rdSubstructLibrary

__all__ = [
    "classify_mols",
    "export_classification_results",
    "search_classes",
]

logger = get_logger(__name__)


def _parse_smiles_to_mols(smiles_items: Iterable[str]) -> list[Mol]:
    """Convert an ordered sequence of SMILES strings to RDKit Mol objects.

    Parameters
    ----------
    smiles_items : Iterable[str]
        SMILES strings to convert.

    Returns
    -------
    list[Mol]
        Mol objects in input order (invalid or header entries are filtered out).
    """
    structures: list[Mol] = []
    n_failed = 0
    for smi in smiles_items:
        if not isinstance(smi, str) or smi.lower() == "smiles":
            continue
        mol = convert_smiles_to_mol(smi)
        if mol is not None:
            structures.append(mol)
        else:
            n_failed += 1
    if n_failed:
        logger.warning(
            f"{n_failed} of {n_failed + len(structures)} input SMILES could not be "
            "parsed and will not be classified.",
        )
    return structures


def _load_classes(
    classes_file: str | None,
    classes_name_id: str | None,
    classes_name_smarts: str | None,
) -> list[dict[str, list[str]]]:
    """Load chemical classes from file or package defaults.

    Parameters
    ----------
    classes_file : str | None
        Optional path to external classes file.
    classes_name_id : str | None
        ID column in external file.
    classes_name_smarts : str | None
        SMARTS column in external file.

    Returns
    -------
    list[dict[str, list[str]]]
        Single-element list containing the class-ID-to-SMARTS mapping.
    """
    if classes_file:
        id_col = classes_name_id or "class"
        smarts_col = classes_name_smarts or "structure"
        c = load_external_classes_file(
            file=classes_file,
            id_name=id_col,
            smarts_name=smarts_col,
        )
    else:
        logger.info("No classes file provided, loading default package classes.")
        c = load_pkg_classes()

    classes_dict: dict[str, list[str]] = {}
    for row in c.iter_rows():
        key, value = row[0], row[1]
        if key is None or value is None:
            continue
        classes_dict.setdefault(str(key), []).append(str(value))

    return [classes_dict]


def _structure_key(result: dict) -> tuple[str, str]:
    """Identify a structure; tautomers can share an InChIKey but not a SMARTS."""
    return (
        str(result.get("structure_inchikey") or ""),
        str(result.get("structure_smarts") or ""),
    )


def _filter_closest_matches(results: list[dict]) -> list[dict]:
    """Filter results to keep only the closest class match(es) per structure.

    Parameters
    ----------
    results : list[dict]
        List of classification result dictionaries.

    Returns
    -------
    list[dict]
        Results retaining only the maximum ``matched_ab`` match(es) for each
        structure (keyed by InChIKey and structure SMARTS).
    """
    max_ab_per_structure: dict[tuple[str, str], int] = {}
    for result in results:
        struct_key = _structure_key(result)
        matched_ab = result["matched_ab"]
        if (
            struct_key not in max_ab_per_structure
            or matched_ab > max_ab_per_structure[struct_key]
        ):
            max_ab_per_structure[struct_key] = matched_ab

    return [
        result
        for result in results
        if result["matched_ab"] == max_ab_per_structure[_structure_key(result)]
    ]


def _normalize_output_suffix(suffix: str | None) -> str:
    """Validate and normalize an optional filename suffix for exported tables."""
    cleaned = suffix.strip() if suffix else ""
    if not cleaned:
        return ""
    if "/" in cleaned or "\\" in cleaned:
        raise InvalidInputError(
            "output_suffix",
            suffix,
            "must not contain path separators",
        )
    return cleaned if cleaned.startswith(("_", "-")) else f"_{cleaned}"


def export_classification_results(
    results: list[dict],
    output_dir: Path | str | None = None,
    *,
    prefix: str = "results",
    suffix: str = "",
) -> None:
    """Export classification results sorted by class match and structure.

    Parameters
    ----------
    results : list[dict]
        List of classification results to export.
    output_dir : Path | str | None
        Target directory. Uses configured ``output_dir`` when None.
    prefix : str
        Filename prefix for ``{prefix}_by_class{suffix}.tsv`` and
        ``{prefix}_by_structure{suffix}.tsv``.
    suffix : str
        Optional suffix appended before ``.tsv`` (leading ``_`` added when
        absent and not starting with ``_`` or ``-``).
    """
    normalized_suffix = _normalize_output_suffix(suffix)
    if not results:
        logger.warning("No results to export.")

    config = get_config()
    output_path = Path(output_dir) if output_dir is not None else config.output_dir

    results_by_match = sorted(results, key=lambda x: x["matched_ab"], reverse=True)
    export_results(
        output=str(output_path / f"{prefix}_by_class{normalized_suffix}.tsv"),
        results=results_by_match,
    )

    results_by_structure = sorted(
        results_by_match,
        key=lambda x: str(x.get("structure_inchikey") or ""),
    )
    export_results(
        output=str(output_path / f"{prefix}_by_structure{normalized_suffix}.tsv"),
        results=results_by_structure,
    )

    logger.info(f"Results exported to {output_path}")


def classify_mols(
    structures: list[Mol] | rdSubstructLibrary.SubstructLibrary,
    classes: list[dict[str, list[str]]],
    *,
    closest_only: bool = True,
    class_hierarchy: dict[str, list[str]] | None = None,
) -> list[dict]:
    """Classify pre-parsed RDKit molecules or a SubstructLibrary against SMARTS classes.

    Stereochemistry given in a class pattern must be present in the structure, so
    structures with undefined stereocenters do not match stereospecific classes.

    Parameters
    ----------
    structures : list[Mol] | rdSubstructLibrary.SubstructLibrary
        Parsed RDKit Mol objects or SubstructLibrary to classify.
    classes : list[dict[str, list[str]]]
        Class dictionary list mapping class IDs to SMARTS patterns.
    closest_only : bool
        Keep only highest ``matched_ab`` match per structure. Default is True.
    class_hierarchy : dict[str, list[str]] | None
        Optional parent-to-children hierarchy mapping. Default is None.

    Returns
    -------
    list[dict]
        Matching classification records.
    """
    if isinstance(structures, list) and not structures:
        return []

    params = SubstructMatchParameters()
    params.useGenericMatchers = True
    params.useChirality = True
    hierarchy = class_hierarchy or {}

    results = list(
        tqdm_bfs_search_classes_generator(
            classes=classes,
            class_hierarchy=hierarchy,
            structures=structures,
            params=params,
        ),
    )
    if closest_only and results:
        return _filter_closest_matches(results)
    return results


def search_classes(
    classes_file: str | None = None,
    classes_name_id: str | None = None,
    classes_name_smarts: str | None = None,
    closest_only: bool = True,
    include_hierarchy: bool = False,
    input_smiles: str | None = None,
    smiles: str | list[str] | None = None,
    export: bool = True,
    output_dir: Path | str | None = None,
    output_suffix: str = "",
) -> list[dict]:
    """Perform substructure search to classify chemical structures.

    Parameters
    ----------
    classes_file : str | None
        Optional path to external classes file. Default is None.
    classes_name_id : str | None
        ID column name. Defaults to ``"class"``.
    classes_name_smarts : str | None
        SMARTS column name. Defaults to ``"structure"``.
    closest_only : bool
        Return only highest ``matched_ab`` match(es) per structure. Default is True.
    include_hierarchy : bool
        Use chemical hierarchy for BFS traversal. Default is False.
    input_smiles : str | None
        Optional path to input SMILES CSV/TSV file. Default is None.
    smiles : str | list[str] | None
        Single SMILES string or list of SMILES strings. Default is None.
    export : bool
        Export results to TSV files when True. Default is True.
    output_dir : Path | str | None
        Target directory for exported TSV files. Default is None.
    output_suffix : str
        Optional suffix appended to exported TSV filenames. Default is ``""``.

    Returns
    -------
    list[dict]
        List of dictionaries with classification results.

    Raises
    ------
    ValueError
        If no structures are provided and ChEMBL fallback fails.
    """
    normalized_suffix = _normalize_output_suffix(output_suffix)
    if not classes_name_id:
        classes_name_id = "class"
    if not classes_name_smarts:
        classes_name_smarts = "structure"

    ordered_smiles: dict[str, None] = {}
    if input_smiles:
        for smi in load_smiles(input=input_smiles):
            ordered_smiles.setdefault(smi, None)
    if smiles:
        if isinstance(smiles, str):
            ordered_smiles.setdefault(smiles, None)
        else:
            for smi in smiles:
                ordered_smiles.setdefault(smi, None)

    structures: list[Mol] | rdSubstructLibrary.SubstructLibrary = _parse_smiles_to_mols(
        ordered_smiles,
    )

    if not structures:
        if smiles is not None or input_smiles is not None:
            logger.warning("No valid structures parsed from supplied input.")
            if export:
                export_classification_results([], output_dir, suffix=output_suffix)
            return []
        logger.info("No structures provided, loading ChEMBL library as fallback.")
        structures = load_latest_chembl()
        if structures is None or len(structures) == 0:
            raise ValueError("No structures available for classification.")

    classes = _load_classes(classes_file, classes_name_id, classes_name_smarts)
    class_hierarchy: dict[str, list[str]] = {}
    if include_hierarchy:
        class_hierarchy = load_pkg_chemical_hierarchy()

    logger.info(
        f"Classifying {len(structures)} structures "
        f"against {len(classes[0])} chemical classes...",
    )

    results = classify_mols(
        structures=structures,
        classes=classes,
        closest_only=closest_only,
        class_hierarchy=class_hierarchy,
    )

    if export:
        output_path = Path(output_dir) if output_dir else None
        export_classification_results(results, output_path, suffix=normalized_suffix)

    logger.info(f"Classification complete. Found {len(results)} matches.")
    return results


if __name__ == "__main__":
    search_classes()
