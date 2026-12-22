"""Build class_id to class_structure mapping from a classes list."""

from __future__ import annotations

__all__ = [
    "get_class_structures",
]


def get_class_structures(classes: list[dict[str, list[str]]]) -> dict[str, list[str]]:
    """Build a merged mapping from class IDs to their SMARTS pattern lists.

    Parameters
    ----------
    classes : list[dict[str, list[str]]]
        List of dicts mapping class IDs to lists of SMARTS patterns.

    Returns
    -------
    dict[str, list[str]]
        Merged mapping from class ID to SMARTS pattern list.
    """
    class_structures: dict[str, list[str]] = {}
    for class_dict in classes:
        for class_id, class_structure in class_dict.items():
            class_structures.setdefault(class_id, []).extend(class_structure)
    return class_structures
