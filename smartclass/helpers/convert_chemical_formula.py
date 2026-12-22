"""Convert chemical formula digits and charges to Unicode subscripts/superscripts."""

from __future__ import annotations

import re

__all__ = [
    "convert_chemical_formula",
]

_SUBSCRIPT_MAP = {
    "0": "₀",
    "1": "₁",
    "2": "₂",
    "3": "₃",
    "4": "₄",
    "5": "₅",
    "6": "₆",
    "7": "₇",
    "8": "₈",
    "9": "₉",
}

_SUPERSCRIPT_MAP = {
    "0": "⁰",
    "1": "¹",
    "2": "²",
    "3": "³",
    "4": "⁴",
    "5": "⁵",
    "6": "⁶",
    "7": "⁷",
    "8": "⁸",
    "9": "⁹",
    "+": "⁺",
    "-": "⁻",
}


def convert_chemical_formula(text: str) -> str:
    """Convert ASCII chemical formula notation to Unicode subscripts/superscripts.

    Parameters
    ----------
    text : str
        ASCII chemical formula (e.g. ``"C6H12O6"`` or ``"Fe+2"``).

    Returns
    -------
    str
        Formatted Unicode formula (e.g. ``"C₆H₁₂O₆"`` or ``"Fe²⁺"``).
    """

    def replace(match: re.Match[str]) -> str:
        number, symbol = match.groups()
        if number:
            if match.start(1) > 0 and text[match.start(1) - 1] in ("+", "-"):
                return "".join(_SUPERSCRIPT_MAP[char] for char in number)
            return "".join(_SUBSCRIPT_MAP[char] for char in number)
        if symbol:
            return _SUPERSCRIPT_MAP[symbol]
        return ""

    pattern = re.compile(r"(\d+)|([+-])")
    result = re.sub(pattern, replace, text)
    # Move `⁺` / `⁻` after the charge magnitude (Wikidata formatting)
    result = re.sub(r"([⁺⁻]+)([⁰¹²³⁴⁵⁶⁷⁸⁹]+)", r"\2\1", result)
    return result


if __name__ == "__main__":
    formulas_to_test = ["C19H36Cl2CrN3O-3", "C29H32Cl2N6O17P4-12"]

    for formula in formulas_to_test:
        convert_chemical_formula(formula)
