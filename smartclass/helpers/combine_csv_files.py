"""Combine multiple CSV or TSV files into a single file."""

from __future__ import annotations

from pathlib import Path

import polars

from smartclass.logging import get_logger

__all__ = [
    "combine_csv_files",
]

logger = get_logger(__name__)


def _infer_separator(path: Path) -> str:
    """Infer delimiter from file extension, defaulting to tab."""
    if path.suffix.lower() == ".csv":
        return ","
    return "\t"


def combine_csv_files(
    input_files: list[str] | str,
    output_file: str,
    separator: str | None = None,
) -> None:
    """Combine multiple CSV/TSV files into a single file.

    Parameters
    ----------
    input_files : list[str] | str
        One or more paths to delimited files to combine.
    output_file : str
        Path where the combined data will be saved.
    separator : str | None
        Field separator used for reading and writing. When ``None``, inferred
        from the extension of the first input file (``.csv`` -> ``,``,
        otherwise ``\\t``).
    """
    if isinstance(input_files, str):
        input_files = [input_files]

    if not input_files:
        raise ValueError("input_files must contain at least one file path")

    read_sep = (
        separator if separator is not None else _infer_separator(Path(input_files[0]))
    )
    out_path = Path(output_file)
    write_sep = separator if separator is not None else _infer_separator(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)

    dfs = [
        polars.read_csv(
            file_path,
            separator=(
                separator
                if separator is not None
                else _infer_separator(Path(file_path))
            ),
        )
        for file_path in input_files
    ]
    concatenated_df = polars.concat(dfs, how="diagonal_relaxed")
    concatenated_df.write_csv(out_path, separator=write_sep)
    logger.debug(
        f"Combined {len(dfs)} files (sep={read_sep!r} -> {write_sep!r}) into {out_path}",
    )


if __name__ == "__main__":
    input_files = [
        "scratch/wikidata_classes_cxsmiles.tsv",
        "scratch/wikidata_classes_smarts.tsv",
        "scratch/wikidata_classes_smiles_canonical.tsv",
        "scratch/wikidata_classes_smiles_isomeric.tsv",
    ]
    output_file = "scratch/wikidata_classes_full.tsv"

    combine_csv_files(input_files, output_file)
    logger.info(output_file)
