"""Fix InChI tautomerization."""

from __future__ import annotations

from typing import cast

from rdkit import Chem
from rdkit.Chem import rdChemReactions

from smartclass.helpers.check_smiles_contains_no_dot import check_smiles_contains_no_dot
from smartclass.helpers.check_smiles_contains_no_isotope import (
    check_smiles_contains_no_isotope,
)

__all__ = [
    "fix_inchi_tautomerization",
]

# Precompiled (target SMARTS, reaction) pairs.
# Based on Richy Leroy (via Jean-Marc Nuzillard), with fixed SMARTS negation
# precedence and hydrogen-preserving tautomer reactions.
_RAW_TRANSFORMATIONS: tuple[tuple[str, str, str], ...] = (
    (
        "Secondary Iminol",
        "[NH0]=C([OH])([!O])",
        "[C:1]([OH:2])=[NH0:3]>>[C:1](=[OH0:2])[NH:3]",
    ),
    (
        "Primary Iminol",
        "[NH1]=C([OH])([!O])",
        "[CD3:1]([OH:2])=[NH1:3]>>[CD3:1](=[OH0D1:2])[NH2:3]",
    ),
    (
        "Secondary Carbamate",
        "[A&!H][NH0]=C([OH])O",
        "[O:4][CD3:1]([OH:2])=[NH0:3]>>[O:4][CD3:1](=[OH0D1:2])[NH:3]",
    ),
    (
        "Primary Carbamate",
        "[NH1]=C([OH])O",
        "[O:2][CD3:3]([OH1:4])=[NH1:5]>>[O:2][CD3:3](=[OH0D1:4])[NH2:5]",
    ),
    (
        "Primary N-Formyl",
        "[CH1]([OH])=[NH1]",
        "[CH1:1]([OH:2])=[NH1:3]>>[CH1:1](=[OH0D1:2])[NH2:3]",
    ),
    (
        "Secondary N-Formyl",
        "[CH1]([OH])=[NH0]",
        "[CH1:1]([OH:2])=[NH0:3]>>[CH1:1](=[OH0D1:2])[NH1:3]",
    ),
    (
        "Enol (CH2)",
        "[!c&CH2]=[!c&C&!$(C[N])]([OH])",
        "[!c&CH2:3]=[!c&C&!$(C[N]):1]([OH:2])>>[CH3:3]-[C:1](=[OH0:2])",
    ),
    (
        "Enol (CH)",
        "[!c&CH1]([!$([CX3])&!O])=[!c&C&!$(C[N])]([OH])",
        "[!c&CH1:3]([!$([CX3])&!O:4])=[!c&C&!$(C[N]):1]([OH:2])>>[CH2:3]([*:4])-[C:1](=[OH0:2])",
    ),
    (
        "Enol (C)",
        "[!c&CH0]([!$([CX3])&!O])([!$([CX3])&!O])=[!c&C&!$(C[N])]([OH])",
        "[!c&CH0:3]([!$([CX3])&!O:4])([!$([CX3])&!O:5])=[!c&C&!$(C[N]):1]([OH:2])>>[CH1:3]([*:4])([*:5])-[C:1](=[OH0:2])",
    ),
    (
        "Enethiol (CH2)",
        "[!c&CH2]=[!c&C]([SHX2])",
        "[!c&CH2:3]=[!c&C:1]([SH:2])>>[CH3:3]-[C:1](=[SH0:2])",
    ),
    (
        "Enethiol (CH)",
        "[!c&CH1]([!$([CX3])&!$([SHX2])])=[!c&C]([SHX2])",
        "[!c&CH1:3]([!$([CX3])&!$([SHX2]):4])=[!c&C:1]([SH:2])>>[CH2:3]([*:4])-[C:1](=[SH0:2])",
    ),
    (
        "Enethiol (C)",
        "[!c&CH0]([!$([CX3])&!$([SHX2])])([!$([CX3])&!$([SHX2])])=[!c&C]([SHX2])",
        "[!c&CH0:3]([!$([CX3])&!$([SHX2]):4])([!$([CX3])&!$([SHX2]):5])=[!c&C:1]([SH:2])>>[CH1:3]([*:4])([*:5])-[C:1](=[SH0:2])",
    ),
)

_COMPILED_TRANSFORMATIONS = tuple(
    (
        cast(Chem.Mol, Chem.MolFromSmarts(smarts)),
        rdChemReactions.ReactionFromSmarts(reaction),
    )
    for _, smarts, reaction in _RAW_TRANSFORMATIONS
)


def fix_inchi_tautomerization(
    smiles: str | None,
    *,
    isomeric: bool = True,
    max_iter: int = 100,
) -> str | None:
    """Apply keto/amide tautomerization fixes to a SMILES string.

    Parameters
    ----------
    smiles : str | None
        Input SMILES string.
    isomeric : bool
        Whether the returned SMILES preserves stereochemistry/isotopes.
        Default is True.
    max_iter : int
        Maximum number of tautomerization rewrite iterations. Default is 100.

    Returns
    -------
    str | None
        Fixed SMILES string (or original SMILES if unchanged/skipped), or
        ``None`` if ``smiles`` is empty or ``None``.
    """
    if not smiles or not isinstance(smiles, str):
        return None
    if not check_smiles_contains_no_dot(smiles):
        return smiles
    if not check_smiles_contains_no_isotope(smiles):
        return smiles

    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return smiles

    changes_count = 0
    for _ in range(max_iter):
        changed = False
        for target, rxn in _COMPILED_TRANSFORMATIONS:
            if not mol.HasSubstructMatch(target):
                continue
            products = rxn.RunReactants((mol,))
            if not products or not products[0]:
                continue
            candidate = products[0][0]
            try:
                Chem.SanitizeMol(candidate)
                Chem.AssignStereochemistry(candidate, force=True, cleanIt=True)
            except ValueError:
                continue
            mol = candidate
            changed = True
            changes_count += 1
            break
        if not changed:
            break

    if changes_count > 0:
        return Chem.MolToSmiles(mol, isomericSmiles=isomeric)
    return smiles


if __name__ == "__main__":
    smiles_to_test = [
        "CC(C)C1=CC[C@H]2C(=C1)CC[C@@H]3[C@@]2(CCC[C@@]3(C)C(=O)O)C",
        "O=C(O)CCC(N=C(O)C(N=C(O)C(N=C(O)C(N)CC=1C=CC=CC1)CC(C)C)CC2=CN=CN2)C(O)=NC(C(O)=NC3C(O)=NCCCC3)C(C)CC",
        "CC[C@H](C)C(N=C(O)[C@@H](CCC(=O)O)N=C(O)[C@H](Cc1cnc[nH]1)N=C(O)[C@H](CC(C)C)N=C(O)[C@H](N)Cc1ccccc1)C(O)=N[C@H]1CCCCN=C1O",
    ]

    for smiles in smiles_to_test:
        fix_inchi_tautomerization(smiles)
