"""Load package chemical classes hierarchy."""

from __future__ import annotations

import csv
from pathlib import Path

from smartclass.exceptions import DataLoadingError
from smartclass.logging import get_logger

__all__ = [
    "load_pkg_chemical_hierarchy",
]

logger = get_logger(__name__)


def load_pkg_chemical_hierarchy(
    file_path: str | Path = "scratch/wikidata_classes_taxonomy.tsv",
) -> dict[str, list[str]]:
    """Load chemical class parent-to-children hierarchy from a TSV file.

    Prefers header columns ``class`` and ``parent`` (as emitted by
    ``classes_taxonomy.rq``). If those column names are absent, falls back
    to columns 2 (index 1) and 3 (index 2) for legacy positional files.

    Parameters
    ----------
    file_path : str | Path
        Path to taxonomy TSV file. Default is ``'scratch/wikidata_classes_taxonomy.tsv'``.

    Returns
    -------
    dict[str, list[str]]
        Mapping from parent class ID/URI to deduplicated ordered list of child
        class IDs/URIs.

    Raises
    ------
    DataLoadingError
        If the file cannot be read or parsed.
    """
    resolved_path = Path(file_path)
    if not resolved_path.exists():
        raise DataLoadingError(str(resolved_path), reason="File not found")

    try:
        hierarchy_sets: dict[str, list[str]] = {}
        seen_edges: dict[str, set[str]] = {}

        with open(resolved_path, encoding="utf-8", newline="") as tsv_file:
            reader = csv.reader(tsv_file, delimiter="\t")
            header = next(reader, None)
            if not header:
                return {}

            if "class" in header and "parent" in header:
                class_idx = header.index("class")
                parent_idx = header.index("parent")
            elif len(header) >= 3:
                class_idx = 1
                parent_idx = 2
            else:
                raise DataLoadingError(
                    str(resolved_path),
                    reason="Expected 'class' and 'parent' columns or at least 3 columns",
                )

            min_cols = max(class_idx, parent_idx) + 1
            for row in reader:
                if len(row) < min_cols:
                    continue
                class_id = row[class_idx].strip()
                parent_id = row[parent_idx].strip()
                if class_id:
                    hierarchy_sets.setdefault(class_id, [])
                    seen_edges.setdefault(class_id, set())
                if parent_id:
                    hierarchy_sets.setdefault(parent_id, [])
                    seen_edges.setdefault(parent_id, set())
                    if class_id and class_id not in seen_edges[parent_id]:
                        hierarchy_sets[parent_id].append(class_id)
                        seen_edges[parent_id].add(class_id)

        logger.debug(f"Loaded {len(hierarchy_sets)} classes from hierarchy file")
        return hierarchy_sets
    except DataLoadingError:
        raise
    except (OSError, csv.Error) as e:
        raise DataLoadingError(str(resolved_path), reason=str(e)) from e


if __name__ == "__main__":
    hierarchy = load_pkg_chemical_hierarchy()
