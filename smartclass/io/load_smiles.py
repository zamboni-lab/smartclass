"""Load SMILES strings from CSV/TSV files."""

from __future__ import annotations

from pathlib import Path

import polars

from smartclass.exceptions import DataLoadingError
from smartclass.logging import get_logger

__all__ = [
    "load_smiles",
]

logger = get_logger(__name__)


def load_smiles(
    input: str | Path,
    column: str = "smiles",
    limit: int | None = None,
) -> list[str]:
    """Load unique SMILES strings from a CSV or TSV file preserving order.

    Parameters
    ----------
    input : str | Path
        Path to the input file (CSV or TSV).
    column : str
        Column containing SMILES strings. Default is ``'smiles'``.
    limit : int | None
        Maximum number of unique SMILES to return. Default is None.

    Returns
    -------
    list[str]
        Unique non-empty SMILES strings in first-seen order.

    Raises
    ------
    DataLoadingError
        If the file cannot be read, column is missing, or ``limit`` is negative.
    """
    if limit is not None and limit < 0:
        raise DataLoadingError(str(input), reason=f"limit must be >= 0, got {limit}")

    input_path = Path(input)
    if not input_path.exists():
        raise DataLoadingError(str(input_path), reason="File not found")

    if limit == 0:
        return []

    try:
        separator = "\t" if input_path.suffix.lower() == ".tsv" else ","
        df = polars.read_csv(
            input_path,
            separator=separator,
            columns=[column],
            schema_overrides={column: polars.String},
        )
        df = df.filter(
            polars.col(column).is_not_null()
            & (polars.col(column).str.strip_chars() != ""),
        )
        series = df[column].unique(maintain_order=True)
        if limit is not None:
            series = series.head(limit)

        unique_smiles = series.to_list()
        logger.debug(f"Loaded {len(unique_smiles)} unique SMILES from {input_path}")
        return unique_smiles

    except polars.exceptions.ColumnNotFoundError as e:
        raise DataLoadingError(
            str(input_path),
            reason=f"Column '{column}' not found in file",
        ) from e
    except Exception as e:
        raise DataLoadingError(str(input_path), reason=str(e)) from e
