"""Load a Polars DataFrame from an external CSV or TSV file with chemical classes."""

from __future__ import annotations

from pathlib import Path

import polars
from polars import DataFrame

from smartclass.exceptions import DataLoadingError

__all__ = ["load_external_classes_file"]


def load_external_classes_file(
    file: str | Path,
    id_name: str = "class",
    smarts_name: str = "structure",
) -> DataFrame:
    """Load chemical class definitions from an external TSV or CSV file.

    Parameters
    ----------
    file : str | Path
        Path to the classes file (``.csv`` uses ``,``, otherwise ``\\t``).
    id_name : str
        Column name for class identifiers. Default is ``'class'``.
    smarts_name : str
        Column name for SMARTS patterns. Default is ``'structure'``.

    Returns
    -------
    DataFrame
        DataFrame with ``class_id`` and ``class_smarts`` string columns
        (rows with null values removed).

    Raises
    ------
    DataLoadingError
        If the file cannot be read or required columns are missing.
    """
    file_path = Path(file)
    separator = "," if file_path.suffix.lower() == ".csv" else "\t"
    try:
        df = polars.read_csv(
            file_path,
            truncate_ragged_lines=True,
            separator=separator,
        )
        return df.select([
            polars.col(id_name).cast(polars.String).alias("class_id"),
            polars.col(smarts_name).cast(polars.String).alias("class_smarts"),
        ]).drop_nulls()
    except Exception as exc:
        raise DataLoadingError(str(file_path), reason=str(exc)) from exc


if __name__ == "__main__":
    df = load_external_classes_file(file="scratch/wikidata_classes_smarts.tsv")
