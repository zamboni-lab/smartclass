"""Load CSV file from path."""

from __future__ import annotations

from pathlib import Path

from polars import DataFrame, read_csv

from smartclass.exceptions import DataLoadingError

__all__ = [
    "load_csv_from_path",
]


def load_csv_from_path(path: str | Path) -> DataFrame:
    """Load a CSV file into a Polars DataFrame.

    Parameters
    ----------
    path : str | Path
        Path to the CSV file.

    Returns
    -------
    DataFrame
        Loaded Polars DataFrame.

    Raises
    ------
    DataLoadingError
        If the file cannot be read.
    """
    try:
        return read_csv(Path(path))
    except Exception as exc:
        raise DataLoadingError(str(path), reason=str(exc)) from exc
