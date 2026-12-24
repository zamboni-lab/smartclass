"""Export a list of dictionaries to a CSV or TSV file."""

from __future__ import annotations

import csv
from pathlib import Path

from smartclass.exceptions import DataExportError
from smartclass.logging import get_logger

__all__ = [
    "export_results",
]

logger = get_logger(__name__)


def export_results(output: str | Path, results: list[dict]) -> None:
    """Export a list of dictionaries to a CSV or TSV file.

    The output format is determined by the file extension:
    - ``.tsv``: Tab-separated values
    - ``.csv`` (or any other extension): Comma-separated values

    Parameters
    ----------
    output : str | Path
        Path to the output file.
    results : list[dict]
        List of dictionaries to export as rows. When empty, a file left at
        ``output`` by an earlier export is removed. Heterogenous keys are merged
        in first-seen order.

    Raises
    ------
    DataExportError
        If the export fails.
    """
    output_path = Path(output)
    if not results:
        logger.debug("No data to export.")
        output_path.unlink(missing_ok=True)
        return

    output_path.parent.mkdir(parents=True, exist_ok=True)
    delimiter = "\t" if output_path.suffix.lower() == ".tsv" else ","
    fieldnames = list(dict.fromkeys(key for row in results for key in row))

    try:
        with open(output_path, "w", newline="", encoding="utf-8") as file:
            writer = csv.DictWriter(file, fieldnames=fieldnames, delimiter=delimiter)
            writer.writeheader()
            writer.writerows(results)
        logger.debug(f"Data exported to {output_path}")
    except (OSError, ValueError) as e:
        raise DataExportError(str(output_path), reason=str(e)) from e


if __name__ == "__main__":
    example_results = [
        {"id": 1, "name": "Alice", "age": 30},
        {"id": 2, "name": "Bob", "age": 25},
        {"id": 3, "name": "Charlie", "age": 35},
    ]
    export_results("output.csv", example_results)
