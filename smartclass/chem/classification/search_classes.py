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
    from rdkit.Chem import Mol

__all__ = [
    "classify_mols",
    "export_classification_results",
    "search_classes",
]

logger = get_logger(__name__)

# Result field names for export
RESULT_FIELDS = [
    "class_id",
    "class_structure",
    "structure_inchikey",
    "structure_smarts",
    "structure_ab",
    "matched_ab",
]


def _parse_smiles_to_mols(smiles_set: set[str]) -> list[Mol]:
    """Convert a set of SMILES strings to RDKit Mol objects.

    Parameters
    ----------
    smiles_set : set[str]
        SMILES strings to convert.

    Returns
    -------
    list[Mol]
        Mol objects (invalid SMILES are filtered out).
    """
    structures = []
    for smi in smiles_set:
        # Skip header rows that might be in the data
        if smi.lower() == "smiles":
            continue
        mol = convert_smiles_to_mol(smi)
        if mol is not None:
            structures.append(mol)
        else:
            logger.debug(f"Failed to parse SMILES: {smi}")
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
        SMARTS patterns.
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

    # Build dictionary mapping class_id to list of SMARTS patterns
    classes_dict: dict[str, list[str]] = {}
    for row in c.iter_rows():
        key = row[0]
        value = row[1]
        if key in classes_dict:
            classes_dict[key].append(value)
        else:
            classes_dict[key] = [value]

    return [classes_dict]


def _filter_closest_matches(results: list[dict]) -> list[dict]:
    """Filter results to keep only the closest class match for each structure.

    Parameters
    ----------
    results : list[dict]
        List of classification results.

    Returns
    -------
    list[dict]
        InChIKey.
    """
    max_ab_per_inchikey: dict[str, int] = {}
    for result in results:
        inchikey = result["structure_inchikey"]
        matched_ab = result["matched_ab"]
        if (
            inchikey not in max_ab_per_inchikey
            or matched_ab > max_ab_per_inchikey[inchikey]
        ):
            max_ab_per_inchikey[inchikey] = matched_ab

    return [
        result
        for result in results
        if result["matched_ab"] == max_ab_per_inchikey[result["structure_inchikey"]]
    ]


def export_classification_results(
    results: list[dict],
    output_dir: Path | None = None,
    *,
    prefix: str = "results",
) -> None:
    """Export classification results sorted by class match and structure.

    Parameters
    ----------
    results : list[dict]
        List of classification results to export.
    output_dir : Path | None
        Target directory. Uses configured ``output_dir`` when None.
    prefix : str
        Filename prefix for ``{prefix}_by_class.tsv`` and ``{prefix}_by_structure.tsv``.
    """
    if not results:
        logger.warning("No results to export.")
        return

    config = get_config()
    output_path = output_dir or config.output_dir
    output_path.mkdir(parents=True, exist_ok=True)

    # Export sorted by matched_ab (descending)
    results_by_match = sorted(results, key=lambda x: x["matched_ab"], reverse=True)
    export_results(
        output=str(output_path / f"{prefix}_by_class.tsv"),
        results=results_by_match,
    )

    # Export sorted by structure
    results_by_structure = sorted(
        results_by_match,
        key=lambda x: x["structure_inchikey"],
    )
    export_results(
        output=str(output_path / f"{prefix}_by_structure.tsv"),
        results=results_by_structure,
    )

    logger.info(f"Results exported to {output_path}")


def classify_mols(
    structures: list[Mol],
    classes: list[dict[str, list[str]]],
    *,
    closest_only: bool = True,
    class_hierarchy: dict[str, list[str]] | None = None,
) -> list[dict]:
    """Classify pre-parsed RDKit molecules against loaded SMARTS class definitions.

    Parameters
    ----------
    structures : list[Mol]
        Parsed RDKit Mol objects to classify.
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
    if not structures:
        return []

    params = SubstructMatchParameters()
    params.useGenericMatchers = True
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
) -> list[dict]:
    """Perform substructure search to classify chemical structures.

        This function matches input structures against a set of chemical class
        definitions using SMARTS patterns. Results include the class ID, matching
        SMARTS pattern, and structural similarity metrics.

    Parameters
    ----------
    classes_file : str | None
        None. Default is None.
    classes_name_id : str | None
        Defaults to "class".
    classes_name_smarts : str | None
        Defaults to "structure".
    closest_only : bool
        True. Default is True.
    include_hierarchy : bool
        False. Default is False.
    input_smiles : str | None
        None. Default is None.
    smiles : str | list[str] | None
        None. Default is None.
    export : bool
        True. Default is True.
    output_dir : Path | str | None
        None. Default is None.

    Returns
    -------
    list[dict]
        List of dictionaries with classification results.

    Raises
    ------
        ValueError
            If no structures are provided and ChEMBL fallback fails.
    """
    if not classes_name_id:
        classes_name_id = "class"
    if not classes_name_smarts:
        classes_name_smarts = "structure"

    # Collect SMILES from all sources
    smiles_set: set[str] = set()
    if input_smiles:
        smiles_set.update(load_smiles(input=input_smiles))
    if smiles:
        if isinstance(smiles, str):
            smiles_set.add(smiles)
        else:
            smiles_set.update(smiles)

    structures = _parse_smiles_to_mols(smiles_set)

    # Fall back to ChEMBL only when neither smiles nor input_smiles was supplied
    if not structures:
        if smiles is not None or input_smiles is not None:
            logger.warning("No valid structures parsed from supplied input.")
            return []
        logger.info("No structures provided, loading ChEMBL library as fallback.")
        structures = load_latest_chembl()
        if not structures:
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

    if export and results:
        output_path = Path(output_dir) if output_dir else None
        export_classification_results(results, output_path)

    logger.info(f"Classification complete. Found {len(results)} matches.")
    return results


if __name__ == "__main__":
    search_classes()
