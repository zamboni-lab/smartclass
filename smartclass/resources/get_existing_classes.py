"""Get existing classes."""

from __future__ import annotations

from smartclass.io.load_json_from_url_or_path import load_json_from_url_or_path
from smartclass.io.load_pkg_file import load_pkg_file

__all__ = [
    "get_existing_classes",
]


def get_existing_classes(existing_classes: dict | None = None) -> None:
    """Download and cache existing chemical class JSON definitions.

    Parameters
    ----------
    existing_classes : dict | None
        Mapping of name to URL string (or single-element list of URL string).
        Uses bundled ``existing_classes.json`` when ``None``.
    """
    if existing_classes is None:
        existing_classes = load_pkg_file("existing_classes.json").to_dict(
            as_series=False,
        )

    for name, value in existing_classes.items():
        url = value[0] if isinstance(value, list) else value
        if isinstance(url, str) and url:
            load_json_from_url_or_path(url, name)


if __name__ == "__main__":
    get_existing_classes()
