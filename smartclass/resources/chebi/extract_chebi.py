"""Extract ChEBI term IDs, InChIKeys, and parent ``is_a`` relations from OBO."""

from __future__ import annotations

import re

from smartclass.io import export_results

__all__ = ["extract_chebi"]

_ID_PATTERN = re.compile(r"^id:\s+(.+)")
_INCHIKEY_PATTERN = re.compile(
    r'^property_value:\s+(?:.+?/chebi/inchikey|chemrof:inchi_key_string)\s+"(.+)"\s+xsd:string',
)
_IS_A_PATTERN = re.compile(r"^is_a:\s+(.+)")


def _flush_term(
    term_data_list: list[dict[str, str | None]],
    current_id: str | None,
    current_inchikey: str | None,
    current_parents: list[str],
) -> None:
    if not current_id:
        return
    clean_id = current_id.replace("CHEBI:", "").strip()
    clean_parents = (
        ";".join(parent.replace("CHEBI:", "").strip() for parent in current_parents)
        if current_parents
        else None
    )
    term_data_list.append({
        "id": clean_id,
        "inchikey": current_inchikey,
        "parent": clean_parents,
    })


def extract_chebi(
    file_path: str = "scratch/chebi.obo",
    output: str = "scratch/chebi_extracted.tsv",
) -> None:
    """Extract ChEBI terms (preserving multi-parent ``is_a`` links) to TSV.

    Parameters
    ----------
    file_path : str
        Path to ``chebi.obo``. Default is ``'scratch/chebi.obo'``.
    output : str
        Output TSV file path. Default is ``'scratch/chebi_extracted.tsv'``.
    """
    term_data_list: list[dict[str, str | None]] = []
    current_id: str | None = None
    current_inchikey: str | None = None
    current_parents: list[str] = []
    in_term = False

    with open(file_path, encoding="utf-8") as file:
        for raw_line in file:
            line = raw_line.strip()
            if line == "[Term]":
                if in_term:
                    _flush_term(
                        term_data_list,
                        current_id,
                        current_inchikey,
                        current_parents,
                    )
                in_term = True
                current_id = None
                current_inchikey = None
                current_parents = []
                continue
            if line.startswith("[") and line.endswith("]"):
                if in_term:
                    _flush_term(
                        term_data_list,
                        current_id,
                        current_inchikey,
                        current_parents,
                    )
                in_term = False
                current_id = None
                current_inchikey = None
                current_parents = []
                continue
            if not in_term:
                continue

            if id_match := _ID_PATTERN.match(line):
                current_id = id_match.group(1).split("!", 1)[0].strip()
            elif inchikey_match := _INCHIKEY_PATTERN.match(line):
                current_inchikey = inchikey_match.group(1).strip()
            elif is_a_match := _IS_A_PATTERN.match(line):
                parent_id = is_a_match.group(1).split("!", 1)[0].strip()
                if parent_id:
                    current_parents.append(parent_id)

    if in_term:
        _flush_term(term_data_list, current_id, current_inchikey, current_parents)

    export_results(output=output, results=term_data_list)


if __name__ == "__main__":
    extract_chebi()
