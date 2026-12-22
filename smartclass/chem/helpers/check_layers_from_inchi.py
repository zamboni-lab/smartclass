"""Check layers from InChI."""

from __future__ import annotations

import re

__all__ = [
    "check_layers_from_inchi",
]


def check_layers_from_inchi(inchi: str | None, layers: list[str]) -> bool:
    """Return True if an InChI string contains any of the specified layers.

    Parameters
    ----------
    inchi : str | None
        InChI string to inspect.
    layers : list[str]
        Layer prefixes to check (e.g. ``["c", "h", "q", "p", "b", "t", "m", "s", "i"]``).

    Returns
    -------
    bool
        True if any requested layer is present, False otherwise.
    """
    if not inchi or not isinstance(inchi, str):
        return False
    return any(
        re.search(rf"/{re.escape(layer)}[^/]*(?=/|$)", inchi) for layer in layers
    )


if __name__ == "__main__":
    inchis_to_test = [
        "InChI=1S/C16H22O9/c1-2-7-8-3-4-22-14(21)9(8)6-23-15(7)25-16-13(20)12(19)11(18)10(5-17)24-16/h2,6-8,10-13,15-20H,1,3-5H2/t7-,8+,10-,11-,12+,13-,15+,16+/m1/s1",
    ]
    layers_to_check = ["b", "t", "m", "s"]

    for inchi in inchis_to_test:
        check_layers_from_inchi(inchi, layers_to_check)
