"""Load JSON from a URL using pooch.retrieve."""

from __future__ import annotations

import json
from typing import Any, cast

import pooch
from requests.exceptions import RequestException

from smartclass.config import get_config
from smartclass.logging import get_logger

__all__ = [
    "load_json_from_url",
]

logger = get_logger(__name__)


def load_json_from_url(url: str) -> dict[str, Any] | list[Any] | None:
    """Download and parse JSON from a URL.

    Parameters
    ----------
    url : str
        URL pointing to a JSON document.

    Returns
    -------
    dict[str, Any] | list[Any] | None
        Parsed JSON content, or ``None`` if downloading or parsing fails.
    """
    config = get_config()
    try:
        cache_dir = config.get_cache_path("json_cache")
        fetcher = pooch.HTTPDownloader(
            timeout=config.http_timeout,
            headers={"User-Agent": config.user_agent},
        )
        data_file = pooch.retrieve(
            url=url,
            known_hash=None,
            path=str(cache_dir),
            downloader=cast(Any, fetcher),
        )
        with open(data_file, encoding="utf-8") as f:
            data = json.load(f)
        logger.debug(f"Got {url} successfully.")
        return data
    except (OSError, ValueError, RequestException) as e:
        logger.debug(f"Failed to get {url}: {e}")
        return None
