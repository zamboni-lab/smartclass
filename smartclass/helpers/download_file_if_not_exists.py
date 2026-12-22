"""Download file if not exists."""

from __future__ import annotations

from pathlib import Path
from typing import Any, cast

import pooch
from requests.exceptions import RequestException

from smartclass.config import get_config
from smartclass.exceptions import NetworkError
from smartclass.logging import get_logger

__all__ = [
    "download_file_if_not_exists",
]

logger = get_logger(__name__)


def download_file_if_not_exists(
    url: str,
    output: str,
    *,
    known_hash: str | None = None,
) -> None:
    """Download a file from the specified URL if it does not already exist.

    Parameters
    ----------
    url : str
        Source URL to download.
    output : str
        Destination file path.
    known_hash : str | None
        Optional expected checksum for Pooch verification. Default is None.

    Raises
    ------
    NetworkError
        If downloading or writing the target file fails.
    """
    out_path = Path(output)
    if out_path.is_file() and out_path.stat().st_size > 0:
        logger.info(f"File already exists at {out_path}")
        return

    out_path.parent.mkdir(parents=True, exist_ok=True)
    config = get_config()
    try:
        fetcher = pooch.HTTPDownloader(
            timeout=config.http_timeout,
            headers={"User-Agent": config.user_agent},
        )
        pooch.retrieve(
            url=url,
            known_hash=known_hash,
            fname=out_path.name,
            path=str(out_path.parent),
            downloader=cast(Any, fetcher),
        )
        logger.info(f"File downloaded and saved to {out_path}")
    except (OSError, ValueError, RequestException) as exc:
        logger.exception(f"Failed to download {url} to {out_path}")
        raise NetworkError(url=url, reason=str(exc)) from exc
