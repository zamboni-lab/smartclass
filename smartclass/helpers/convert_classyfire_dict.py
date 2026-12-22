"""Extract CHEMONT IDs from a ClassyFire JSON file to a text file."""

from __future__ import annotations

import json
from pathlib import Path

from smartclass.logging import get_logger

__all__ = [
    "convert_classyfire_dict",
]

logger = get_logger(__name__)


def convert_classyfire_dict(
    classyfire_json: str = "scratch/classyfire.json",
    output: str = "scratch/chemontids.txt",
) -> None:
    """Write ``chemont_id`` values from a ClassyFire JSON list to a text file.

    Parameters
    ----------
    classyfire_json : str
        Path to input ClassyFire JSON file. Default is ``'scratch/classyfire.json'``.
    output : str
        Path to output text file. Default is ``'scratch/chemontids.txt'``.
    """
    with open(classyfire_json, encoding="utf-8") as json_file:
        data = json.load(json_file)

    output_path = Path(output)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    with open(output_path, "w", encoding="utf-8") as txt_file:
        for item in data:
            chemont_id = item.get("chemont_id")
            if chemont_id:
                txt_file.write(chemont_id + "\n")

    logger.debug(f"CHEMONTIDs have been written to {output_path}")
