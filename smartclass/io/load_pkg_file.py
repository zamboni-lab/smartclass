"""Load data files bundled with the smartclass package."""

from __future__ import annotations

import importlib.resources
from pathlib import Path
from typing import TYPE_CHECKING

from smartclass.exceptions import DataLoadingError
from smartclass.io.load_csv_from_path import load_csv_from_path
from smartclass.io.load_json_from_path import load_json_from_path
from smartclass.io.load_tsv_from_path import load_tsv_from_path
from smartclass.logging import get_logger

if TYPE_CHECKING:
    from polars import DataFrame

__all__ = ["load_pkg_file"]

logger = get_logger(__name__)


def load_pkg_file(file: str, directory: str = "smartclass.data") -> DataFrame:
    """Load data from a package-bundled file into a Polars DataFrame.

    Supports TSV, CSV, and JSON file formats.

    Parameters
    ----------
    file : str
        Name of the file to load (e.g., ``"classes_smarts.tsv"``).
    directory : str
        Package data module path. Default is ``"smartclass.data"``.

    Returns
    -------
    DataFrame
        DataFrame containing the loaded data.

    Raises
    ------
    DataLoadingError
        If the file cannot be loaded or format is unsupported.
    """
    try:
        ref = importlib.resources.files(directory) / file
        suffix = Path(file).suffix.lower()
        with importlib.resources.as_file(ref) as path:
            path_str = str(path)
            if suffix == ".tsv":
                return load_tsv_from_path(path_str)
            if suffix == ".csv":
                return load_csv_from_path(path_str)
            if suffix == ".json":
                from polars import DataFrame

                return DataFrame(load_json_from_path(path_str))
            raise DataLoadingError(
                file,
                reason=f"Unsupported file format: {suffix or 'none'}",
            )
    except DataLoadingError:
        raise
    except Exception as e:
        raise DataLoadingError(file, reason=str(e)) from e


if __name__ == "__main__":
    df1 = load_pkg_file(file="chemontids__wdids.tsv")
    df2 = load_pkg_file(file="classes_smarts.tsv")
    df3 = load_pkg_file(file="mia_smarts.tsv")
