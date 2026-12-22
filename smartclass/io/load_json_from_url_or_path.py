"""Load JSON from URL or local cache."""

from __future__ import annotations

from pathlib import Path
from typing import Any

from smartclass.config import get_config
from smartclass.exceptions import InvalidInputError
from smartclass.io.export_dict_to_json import export_dict_to_json
from smartclass.io.load_json_from_path import load_json_from_path
from smartclass.io.load_json_from_url import load_json_from_url
from smartclass.logging import get_logger

__all__ = [
    "load_json_from_url_or_path",
]

logger = get_logger(__name__)


def load_json_from_url_or_path(
    url: str,
    name: str,
    cache_dir: str | Path | None = None,
) -> dict[str, Any] | list[Any] | None:
    """Load JSON from a cached local file or fetch it from a URL and cache it.

    Parameters
    ----------
    url : str
        URL to fetch the JSON document from if not cached.
    name : str
        Base filename (without ``.json`` extension and without path separators).
    cache_dir : str | Path | None
        Optional directory for cached JSON files. Defaults to ``get_config().cache_dir``.

    Returns
    -------
    dict[str, Any] | list[Any] | None
        Loaded JSON data, or ``None`` if loading failed.

    Raises
    ------
    InvalidInputError
        If ``name`` contains path traversal components.
    """
    if not name or Path(name).name != name or name in {".", ".."}:
        raise InvalidInputError(
            "name",
            name,
            reason="Cache filename must not contain path separators",
        )

    target_dir = Path(cache_dir) if cache_dir is not None else get_config().cache_dir
    file_path = target_dir / f"{name}.json"

    if file_path.is_file():
        logger.debug(f"JSON file {file_path} already exists. Loading from the file.")
        return load_json_from_path(path=str(file_path))

    data = load_json_from_url(url=url)
    if data is not None:
        export_dict_to_json(dic=data, output=file_path)
    return data
