"""Check SMILES validity."""

from __future__ import annotations

from smartclass.chem.conversion.convert_smiles_to_mol import convert_smiles_to_mol
from smartclass.resources.wikidata.transforms._mass import strip_wikidata_prefix


def check_smiles(result: dict) -> dict | None:
    """Check whether a SMILES string is chemically valid.

    Parameters
    ----------
    result : dict
        Query result dictionary with ``structure`` and ``smiles``.

    Returns
    -------
    dict | None
        ``{"qid": ..., "smiles": '"..."'}`` when the SMILES is invalid,
        or ``None`` when it is valid.
    """
    smiles = result.get("smiles", "")
    qid = strip_wikidata_prefix(result.get("structure"))
    if convert_smiles_to_mol(smiles) is None:
        return {
            "qid": qid,
            "smiles": f'"{smiles}"',
        }
    return None
