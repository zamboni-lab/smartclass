"""Send a GET request to a SPARQL endpoint and retrieve JSON data."""

from __future__ import annotations

import random
import time

import requests
from requests.exceptions import RequestException

from smartclass.config import get_config
from smartclass.exceptions import NetworkError
from smartclass.logging import get_logger

__all__ = ["get_request"]

logger = get_logger(__name__)


def get_request(
    url: str,
    query: str,
    max_retries: int | None = None,
    base_delay: float | None = None,
    timeout: int | None = None,
) -> list[dict[str, str]]:
    """Send a GET request to a SPARQL endpoint and retrieve JSON data.

        Uses exponential backoff with jitter for retries. Falls back to QLever
        endpoint if the primary endpoint fails.

    Parameters
    ----------
    url : str
        URL.
    query : str
        SPARQL query string.
    max_retries : int | None
        None. Default is None.
    base_delay : float | None
        Base delay (seconds) for backoff. Uses config default if None. Default is None.
    timeout : int | None
        None. Default is None.

    Returns
    -------
    list[dict[str, str]]
        List of dictionaries representing query results.

    Raises
    ------
        NetworkError
            If the request fails after all retries.
    """
    config = get_config()

    # Use config defaults if not specified
    max_retries = max_retries if max_retries is not None else config.http_max_retries
    base_delay = base_delay if base_delay is not None else config.http_base_delay
    timeout = timeout if timeout is not None else config.http_timeout

    if max_retries < 1:
        raise ValueError(f"max_retries must be at least 1, got {max_retries}")

    headers = {
        "User-Agent": config.user_agent,
        "Accept": "application/sparql-results+json",
    }

    params = {
        "format": "json",
        "query": query,
    }

    attempt = 0

    while attempt < max_retries:
        response = None
        try:
            response = requests.get(
                url,
                headers=headers,
                params=params,
                timeout=timeout,
            )
            response.raise_for_status()

            try:
                data = response.json()
            except ValueError as e:
                raise NetworkError(
                    url=url,
                    status_code=response.status_code,
                    reason=f"Invalid JSON response: {e}",
                ) from e
            if not isinstance(data, dict):
                raise NetworkError(
                    url=url,
                    status_code=response.status_code,
                    reason="Expected JSON object from SPARQL endpoint",
                )
            bindings = data.get("results", {}).get("bindings", [])

            results = [
                {
                    key: value["value"]
                    for key, value in binding.items()
                    if "value" in value
                }
                for binding in bindings
            ]

            logger.info(f"Query successful: {len(results)} results retrieved.")
            return results

        except RequestException as e:
            # NOTE: `requests.Response.__bool__` is False for 4xx/5xx responses,
            # so test for None explicitly instead of truthiness.
            status_code = response.status_code if response is not None else None
            retriable_codes = {429, 500, 502, 503, 504}

            if status_code in retriable_codes and attempt < max_retries - 1:
                wait_time = base_delay * (2**attempt) + random.uniform(0, 1)
                logger.warning(
                    f"Request failed (status {status_code}). "
                    f"Retry in {wait_time:.1f}s ({attempt + 1}/{max_retries})...",
                )
                time.sleep(wait_time)
                attempt += 1
            elif url != config.qlever_endpoint:
                logger.warning(
                    f"Request failed with status {status_code}. "
                    "Trying fallback QLever endpoint...",
                )
                url = config.qlever_endpoint
                attempt = 0  # Reset attempts for fallback
            else:
                raise NetworkError(
                    url=url,
                    status_code=status_code,
                    reason=str(e),
                ) from e

    return []
