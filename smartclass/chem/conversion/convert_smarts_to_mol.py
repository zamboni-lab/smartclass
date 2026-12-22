"""Convert a structure SMARTS (or CXSMILES/SMILES fallback) to an RDKit query Mol."""

from __future__ import annotations

from rdkit import Chem
from rdkit.Chem import Mol, MolFromSmarts, MolFromSmiles

from smartclass.chem.helpers.check_mol import check_mol

__all__ = [
    "convert_smarts_to_mol",
]


def convert_smarts_to_mol(smarts: str | None) -> Mol | None:
    """Convert a SMARTS pattern (or CXSMILES/SMILES fallback) to an RDKit Mol.

    SMARTS query molecules are intentionally *not* passed through full
    ``SanitizeMol`` because valid query patterns (such as partial aromatic
    rings) fail standard sanitization. Generic query properties (e.g.
    CXSMARTS ``|$CAL_p$|`` atom labels) are activated automatically.

    Parameters
    ----------
    smarts : str | None
        SMARTS, CXSMARTS, CXSMILES, or SMILES string.

    Returns
    -------
    Mol | None
        Compiled RDKit query Mol object, or ``None`` if parsing fails.
    """
    if not smarts or not isinstance(smarts, str):
        return None

    # Try SMARTS first; if that fails, fall back to SMILES/CXSMILES parsing.
    mol = MolFromSmarts(smarts)
    if mol is not None:
        mol.UpdatePropertyCache(strict=False)
        Chem.GetSymmSSSR(mol)
        Chem.SetGenericQueriesFromProperties(mol)
        return mol

    mol = MolFromSmiles(smarts)
    if mol is None:
        return None

    mol, errors = check_mol(mol)
    if errors:
        return None

    Chem.SetGenericQueriesFromProperties(mol)
    return mol


if __name__ == "__main__":
    smarts_to_test = [
        "[#8]-[#6]-[#6@H]-1-[#8]-[#6@@H](-[#8]-[#6@@H]-2-[#8]-[#6]=[#6]-3-[#6@@H](-[#6]-[#6]-[#8]-[#6]-3=O)-[#6@H]-2-[#6]=[#6])-[#6@H](-[#8])-[#6@@H](-[#8])-[#6@@H]-1-[#8]",
    ]

    for smarts in smarts_to_test:
        convert_smarts_to_mol(smarts)
