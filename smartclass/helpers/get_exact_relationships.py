"""Parse EXACT synonyms from a ChemOnt OBO archive into a ChEBI mapping."""

from __future__ import annotations

import re
import zipfile

from smartclass.exceptions import DataLoadingError
from smartclass.logging import get_logger

__all__ = [
    "get_exact_relationships",
]

logger = get_logger(__name__)


def get_exact_relationships(
    obo_file_path: str = "scratch/ChemOnt_2_1.obo.zip",
) -> dict[str, list[tuple[str, str]]]:
    """Extract exact ChEBI synonym mappings from a ChemOnt OBO zip archive.

    Parameters
    ----------
    obo_file_path : str
        Path to the ChemOnt OBO zip file. Default is ``'scratch/ChemOnt_2_1.obo.zip'``.

    Returns
    -------
    dict[str, list[tuple[str, str]]]
        Mapping from ChemOnt term ID to list of ``(synonym, ChEBI numeric ID)`` pairs.

    Raises
    ------
    DataLoadingError
        If the zip archive contains no ``.obo`` file.
    """
    chebi_synonyms: dict[str, list[tuple[str, str]]] = {}
    with zipfile.ZipFile(obo_file_path, "r") as z:
        obo_members = [
            info
            for info in z.infolist()
            if not info.is_dir()
            and info.filename.lower().endswith(".obo")
            and "__MACOSX" not in info.filename
        ]
        if not obo_members:
            raise DataLoadingError(
                obo_file_path,
                reason="Archive contains no .obo file",
            )
        with z.open(obo_members[0]) as obo_file:
            content = obo_file.read().decode("utf-8")

    current_id: str | None = None
    in_term = False
    for raw_line in content.splitlines():
        line = raw_line.strip()
        if line == "[Term]":
            in_term = True
            current_id = None
            continue
        if line.startswith("[") and line.endswith("]"):
            in_term = False
            current_id = None
            continue
        if not in_term:
            continue
        if line.startswith("id: "):
            current_id = line.split(": ", 1)[1].strip()
        elif line.startswith("synonym: ") and "EXACT" in line and current_id:
            synonym_match = re.match(
                r"""synonym: "(.*?)" EXACT ChEBI_TERM \[CHEBI:(\d+)\]""",
                line,
            )
            if synonym_match:
                synonym = synonym_match.group(1)
                chebi_id = synonym_match.group(2)
                chebi_synonyms.setdefault(current_id, []).append((synonym, chebi_id))
    return chebi_synonyms


if __name__ == "__main__":
    chebi_synonyms = get_exact_relationships()
    for term_id, synonyms in chebi_synonyms.items():
        logger.debug("CHEMONT ID: %s", term_id)
        for _synonym, chebi_id in synonyms:
            logger.debug("ChEBI ID: CHEBI:%s", chebi_id)
