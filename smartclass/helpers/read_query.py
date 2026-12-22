"""Read SPARQL queries from files or URLs."""

from __future__ import annotations

from pathlib import Path

import requests

from smartclass.config import get_config
from smartclass.exceptions import DataLoadingError
from smartclass.logging import get_logger

__all__ = [
    "read_query",
]

logger = get_logger(__name__)


def read_query(query: str | Path) -> str:
    """Read a SPARQL query from a local file path or HTTP(S) URL.

    Parameters
    ----------
    query : str | Path
        Local file path or HTTP(S) URL string. (Pass URLs as ``str``, not ``Path``.)

    Returns
    -------
    str
        SPARQL query string.

    Raises
    ------
    DataLoadingError
        If the query cannot be loaded.
    """
    query_str = str(query)
    if query_str.startswith(("http://", "https://")):
        config = get_config()
        try:
            response = requests.get(
                query_str,
                timeout=config.http_timeout,
                headers={"User-Agent": config.user_agent},
            )
            response.raise_for_status()
            return response.text
        except requests.RequestException as e:
            raise DataLoadingError(query_str, reason=str(e)) from e

    query_path = Path(query)
    if not query_path.exists():
        raise DataLoadingError(str(query_path), reason="File not found")
    try:
        return query_path.read_text(encoding="utf-8")
    except OSError as e:
        raise DataLoadingError(str(query_path), reason=str(e)) from e
