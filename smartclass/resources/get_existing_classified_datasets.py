"""Get existing classified datasets."""

from __future__ import annotations

import os

from smartclass.helpers.download_file_if_not_exists import download_file_if_not_exists
from smartclass.io.load_pkg_file import load_pkg_file

__all__ = [
    "get_existing_classified_datasets",
]


def get_existing_classified_datasets(
    existing_classified_datasets: dict | None = None,
) -> None:
    """Download existing classified chemical datasets into ``scratch/``.

    Parameters
    ----------
    existing_classified_datasets : dict | None
        Mapping of filename to URL string (or single-element list of URL string).
        Uses bundled ``existing_classified_datasets.json`` when ``None``.
    """
    if existing_classified_datasets is None:
        existing_classified_datasets = load_pkg_file(
            "existing_classified_datasets.json",
        ).to_dict(as_series=False)

    for name, value in existing_classified_datasets.items():
        url = value[0] if isinstance(value, list) else value
        if isinstance(url, str) and url:
            download_file_if_not_exists(url, os.path.join("scratch", name))


if __name__ == "__main__":
    get_existing_classified_datasets()
