"""Extract unique SMILES from a LOTUS processed metadata CSV export."""

from __future__ import annotations

import argparse
import gzip
from pathlib import Path

import polars

__all__ = [
    "extract_lotus_smiles",
]


def extract_lotus_smiles(input_path: Path | str, output_path: Path | str) -> Path:
    """Extract unique SMILES strings from a LOTUS metadata CSV file.

    Parameters
    ----------
    input_path : Path | str
        Input LOTUS metadata CSV (plain or ``.csv.gz``).
    output_path : Path | str
        Destination ``.csv.gz`` file path for deduplicated ``smiles`` rows.

    Returns
    -------
    Path
        Path to the written gzip-compressed CSV file.
    """
    src = Path(input_path)
    dst = Path(output_path)
    dst.parent.mkdir(parents=True, exist_ok=True)

    lotus = (
        polars
        .read_csv(src, columns=["structure_smiles"])
        .drop_nulls("structure_smiles")
        .unique("structure_smiles", maintain_order=True)
        .rename({"structure_smiles": "smiles"})
    )
    with gzip.open(dst, "wb") as handle:
        handle.write(lotus.write_csv().encode("utf-8"))
    return dst


def main(argv: list[str] | None = None) -> None:
    """CLI entry point for extracting unique SMILES from LOTUS metadata."""
    parser = argparse.ArgumentParser(
        description="Extract unique LOTUS SMILES to gzip CSV.",
    )
    parser.add_argument("input_path", type=Path, help="LOTUS metadata CSV path.")
    parser.add_argument("output_path", type=Path, help="Output .csv.gz path.")
    args = parser.parse_args(argv)
    extract_lotus_smiles(args.input_path, args.output_path)


if __name__ == "__main__":
    main()
