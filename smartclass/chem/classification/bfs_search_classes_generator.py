"""Perform substructure search for chemical classes and yield results.

This module implements Breadth-First Search (BFS) traversal of chemical
class hierarchies for efficient substructure matching.
"""

from __future__ import annotations

from collections import deque
from collections.abc import Generator, Iterator
from typing import TYPE_CHECKING

from tqdm import tqdm

from smartclass.chem.classification.get_class_structures import get_class_structures
from smartclass.chem.classification.search_class import search_class
from smartclass.logging import get_logger

if TYPE_CHECKING:
    from rdkit.Chem import Mol, SubstructMatchParameters, rdSubstructLibrary

__all__ = [
    "bfs_search_classes_generator",
    "tqdm_bfs_search_classes_generator",
]

logger = get_logger(__name__)

# Type aliases for clarity
ClassDict = dict[str, list[str]]
ClassHierarchy = dict[str, list[str]]
MatchResult = dict[str, str | int]


def _search_single_class(
    class_id: str,
    class_structure: list[str],
    structures: list[Mol] | rdSubstructLibrary.SubstructLibrary,
    params: SubstructMatchParameters,
    structure_cache: dict[int, dict[str, str | int]],
) -> Iterator[MatchResult]:
    """Search a single class against all structures."""
    results = search_class(
        class_dict={class_id: class_structure},
        structures=structures,
        params=params,
        structure_cache=structure_cache,
    )
    yield from results


def bfs_search_classes_generator(
    classes: list[ClassDict],
    structures: list[Mol] | rdSubstructLibrary.SubstructLibrary,
    params: SubstructMatchParameters,
    class_hierarchy: ClassHierarchy | None = None,
) -> Generator[MatchResult]:
    """Perform substructure search using Breadth-First Search traversal.

    When a class hierarchy is provided, classes are searched in BFS order
    starting from root classes. Children of nodes without SMARTS patterns
    are still enqueued and searched.

    Parameters
    ----------
    classes : list[ClassDict]
        List of dicts mapping class IDs to lists of SMARTS patterns.
    structures : list[Mol] | rdSubstructLibrary.SubstructLibrary
        Mol objects or SubstructLibrary to classify.
    params : SubstructMatchParameters
        Parameters for substructure matching.
    class_hierarchy : ClassHierarchy | None
        Optional parent-to-children mapping for hierarchical search. Default is None.

    Yields
    ------
    MatchResult
        Matching classification record for each structure-class pair found.
    """
    class_structures = get_class_structures(classes)
    searched_classes: set[str] = set()
    structure_cache: dict[int, dict[str, str | int]] = {}

    # Phase 1: Search hierarchical classes in BFS order starting from roots.
    if class_hierarchy:
        all_children = {
            child for children in class_hierarchy.values() for child in children
        }
        roots = [
            class_id for class_id in class_hierarchy if class_id not in all_children
        ]
        # Append remaining keys to ensure nodes in cycles are still traversed.
        ordered_starts = roots + [
            class_id for class_id in class_hierarchy if class_id not in set(roots)
        ]
        queue: deque[str] = deque(ordered_starts)
        visited: set[str] = set()

        while queue:
            current_class_id = queue.popleft()
            if current_class_id in visited:
                continue
            visited.add(current_class_id)

            class_structure = class_structures.get(current_class_id)
            if class_structure is not None:
                yield from _search_single_class(
                    current_class_id,
                    class_structure,
                    structures,
                    params,
                    structure_cache,
                )
                searched_classes.add(current_class_id)
            else:
                logger.debug(f"No SMARTS pattern for class: {current_class_id}")

            # Always enqueue children even when parent has no SMARTS pattern.
            for child_class in class_hierarchy.get(current_class_id, []):
                if child_class not in visited and child_class not in searched_classes:
                    queue.append(child_class)

    # Phase 2: Search remaining non-hierarchical classes (no duplicate searches).
    for class_id, class_structure_list in class_structures.items():
        if class_id in searched_classes:
            continue
        yield from _search_single_class(
            class_id,
            class_structure_list,
            structures,
            params,
            structure_cache,
        )
        searched_classes.add(class_id)


def tqdm_bfs_search_classes_generator(
    classes: list[ClassDict],
    structures: list[Mol] | rdSubstructLibrary.SubstructLibrary,
    params: SubstructMatchParameters,
    class_hierarchy: ClassHierarchy | None = None,
) -> Generator[MatchResult]:
    """BFS search with tqdm progress bar.

    Wraps :func:`bfs_search_classes_generator` with a tqdm progress indicator.

    Parameters
    ----------
    classes : list[ClassDict]
        List of dicts mapping class IDs to SMARTS patterns.
    structures : list[Mol] | rdSubstructLibrary.SubstructLibrary
        RDKit Mol objects or SubstructLibrary to classify.
    params : SubstructMatchParameters
        Parameters forwarded to RDKit substructure matching.
    class_hierarchy : ClassHierarchy | None
        Optional parent-to-children mapping for hierarchical BFS. Default is None.

    Yields
    ------
    MatchResult
        Match information dictionary for each structure-class pair found.
    """
    with tqdm(desc="Searching classes", unit=" matches") as pbar:
        for result in bfs_search_classes_generator(
            classes,
            structures,
            params,
            class_hierarchy,
        ):
            yield result
            pbar.update(1)


if __name__ == "__main__":
    from rdkit.Chem import SubstructMatchParameters

    from smartclass.io import load_pkg_chemical_hierarchy, load_pkg_classes
    from smartclass.resources.chembl import load_latest_chembl

    c = load_pkg_classes()
    classes_dict: ClassDict = {}
    for row in c.iter_rows():
        if row[0] is not None and row[1] is not None:
            classes_dict.setdefault(row[0], []).append(row[1])
    classes = [classes_dict]

    class_hierarchy = load_pkg_chemical_hierarchy()
    structures = load_latest_chembl()

    params = SubstructMatchParameters()
    params.maxMatches = 100
    params.useGenericMatchers = True

    results_bfs = list(
        bfs_search_classes_generator(
            classes=classes,
            class_hierarchy=class_hierarchy,
            structures=structures,
            params=params,
        ),
    )
    logger.info(f"Found {len(results_bfs)} matches")
