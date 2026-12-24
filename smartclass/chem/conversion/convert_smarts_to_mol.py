"""Convert a structure SMARTS (or CXSMILES/SMILES fallback) to an RDKit query Mol."""

from __future__ import annotations

from rdkit import Chem, rdBase
from rdkit.Chem import Mol, MolFromSmarts, MolFromSmiles

__all__ = [
    "convert_smarts_to_mol",
]


def _count_aromatic(mol: Mol) -> int:
    """Return the number of aromatic atoms."""
    return sum(atom.GetIsAromatic() for atom in mol.GetAtoms())


def convert_smarts_to_mol(smarts: str | None) -> Mol | None:
    """Convert a SMARTS pattern (or CXSMILES/SMILES fallback) to an RDKit Mol.

    SMARTS query molecules are intentionally *not* passed through full
    ``SanitizeMol`` because valid query patterns (such as partial aromatic
    rings) fail standard sanitization. Strings that only describe an aromatic
    ring when read as SMILES (Kekule notation) are parsed as SMILES. Generic
    query properties (e.g. CXSMARTS ``|$CAL_p$|`` atom labels) are activated
    automatically.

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

    mol = MolFromSmarts(smarts)
    with rdBase.BlockLogs():
        smiles_mol = MolFromSmiles(smarts)
    # A Kekule ring read as SMARTS cannot match the aromatic ring of a sanitized Mol.
    if mol is not None and (
        smiles_mol is None or _count_aromatic(smiles_mol) <= _count_aromatic(mol)
    ):
        mol.UpdatePropertyCache(strict=False)
        Chem.GetSymmSSSR(mol)
        Chem.SetGenericQueriesFromProperties(mol)
        return mol

    if smiles_mol is None:
        return None
    # Hydrogen-less atoms such as [#6] carry radicals in SMILES, but not in SMARTS.
    for atom in smiles_mol.GetAtoms():
        atom.SetNumRadicalElectrons(0)
    query_parameters = Chem.AdjustQueryParameters.NoAdjustments()
    query_parameters.makeDummiesQueries = True
    query = Chem.AdjustQueryProperties(smiles_mol, query_parameters)
    Chem.SetGenericQueriesFromProperties(query)
    return query


if __name__ == "__main__":
    smarts_to_test = [
        "[#8]-[#6]-[#6@H]-1-[#8]-[#6@@H](-[#8]-[#6@@H]-2-[#8]-[#6]=[#6]-3-[#6@@H](-[#6]-[#6]-[#8]-[#6]-3=O)-[#6@H]-2-[#6]=[#6])-[#6@H](-[#8])-[#6@@H](-[#8])-[#6@@H]-1-[#8]",
    ]

    for smarts in smarts_to_test:
        convert_smarts_to_mol(smarts)
