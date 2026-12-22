"""Export dict to json."""

from __future__ import annotations

import json
from pathlib import Path

from smartclass.exceptions import DataExportError
from smartclass.logging import get_logger

__all__ = [
    "export_dict_to_json",
]

logger = get_logger(__name__)


def export_dict_to_json(dic: dict | list, output: str | Path) -> None:
    """Export a dictionary or list to a JSON file.

    Parameters
    ----------
    dic : dict | list
        JSON-serializable dictionary or list.
    output : str | Path
        Output file path (parent directories are created automatically).

    Raises
    ------
    DataExportError
        If the file cannot be written.
    """
    output_path = Path(output)
    try:
        output_path.parent.mkdir(parents=True, exist_ok=True)
        with open(output_path, "w", encoding="utf-8") as f:
            json.dump(dic, f, ensure_ascii=False, indent=4)
        logger.debug(f"Saved dict to {output_path}")
    except (OSError, TypeError, ValueError) as exc:
        raise DataExportError(str(output_path), reason=str(exc)) from exc
