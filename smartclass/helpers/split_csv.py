"""Split a CSV or TSV file into multiple smaller files."""

from __future__ import annotations

import csv
import itertools
import os

__all__ = [
    "split_csv",
]


def split_csv(
    input_file: str,
    output_dir: str,
    lines_per_file: int = 5000,
    delimiter: str = ",",
) -> None:
    """Split a delimited file into smaller files keeping the header row.

    Parameters
    ----------
    input_file : str
        Path to the source delimited file.
    output_dir : str
        Directory where the split files are written.
    lines_per_file : int
        Maximum number of data rows per output file. Default is 5000.
    delimiter : str
        Field delimiter character. Default is ``","``.
    """
    if lines_per_file <= 0:
        raise ValueError("lines_per_file must be a positive integer")

    os.makedirs(output_dir, exist_ok=True)
    ext = ".tsv" if delimiter == "\t" else ".csv"

    with open(input_file, newline="", encoding="utf-8") as csvfile:
        reader = csv.reader(csvfile, delimiter=delimiter)
        header = next(reader, None)
        if header is None:
            return

        file_count = 1
        for chunk in iter(lambda: list(itertools.islice(reader, lines_per_file)), []):
            output_file_path = os.path.join(output_dir, f"split_{file_count}{ext}")
            file_count += 1
            with open(output_file_path, "w", newline="", encoding="utf-8") as out_f:
                writer = csv.writer(out_f, delimiter=delimiter)
                writer.writerow(header)
                writer.writerows(chunk)


if __name__ == "__main__":
    input_file = "scratch/maintenance_improve_subclasses_inchikeys_2.csv"
    output_directory = "scratch/output"
    lines_per_file = 5000

    split_csv(input_file, output_directory, lines_per_file)
