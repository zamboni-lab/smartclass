"""Check stereochemistry."""

from __future__ import annotations

from rdkit import Chem
from rdkit.Chem import Mol
from rdkit.Chem.rdEnumerateStereoisomers import (
    StereoEnumerationOptions,
    StereoisomerEnumerator,
)

from smartclass.logging import get_logger

__all__ = [
    "check_missing_stereochemistry",
]

logger = get_logger(__name__)


def check_missing_stereochemistry(
    smiles: str | None,
    use_legacy: bool = False,
) -> bool | None:
    """Check whether a SMILES string has ambiguous/missing stereochemistry.

    Parameters
    ----------
    smiles : str | None
        SMILES string to inspect.
    use_legacy : bool
        Use RDKit's legacy stereo perception during analysis. Default is False.

    Returns
    -------
    bool | None
        ``True`` if stereochemistry is ambiguous (multiple possible
        stereoisomers), ``False`` if fully defined, or ``None`` if the SMILES
        could not be parsed.
    """
    if not smiles or not isinstance(smiles, str):
        return None

    prev_nontetra = Chem.GetAllowNontetrahedralChirality()
    prev_legacy = Chem.GetUseLegacyStereoPerception()
    try:
        # See https://github.com/rdkit/rdkit/issues/6217
        Chem.SetAllowNontetrahedralChirality(False)
        Chem.SetUseLegacyStereoPerception(use_legacy)
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            return None

        Chem.FindPotentialStereoBonds(mol, cleanIt=False)
        stereo_info = Chem.FindPotentialStereo(mol, cleanIt=False, flagPossible=True)
        ambiguous_count = sum(
            1
            for element in stereo_info
            if element.specified
            in (Chem.StereoSpecified.Unspecified, Chem.StereoSpecified.Unknown)
        )
        if ambiguous_count == 0:
            return False
        return count_multiple_stereoisomers(mol)
    finally:
        Chem.SetAllowNontetrahedralChirality(prev_nontetra)
        Chem.SetUseLegacyStereoPerception(prev_legacy)


def count_multiple_stereoisomers(mol: Mol) -> bool:
    """Return True if more than one stereoisomer can be enumerated.

    Parameters
    ----------
    mol : Mol
        RDKit molecule object.

    Returns
    -------
    bool
        ``True`` if more than one stereoisomer is possible, ``False`` otherwise.
    """
    return (
        StereoisomerEnumerator(
            mol,
            StereoEnumerationOptions(tryEmbedding=True),
        ).GetStereoisomerCount()
        > 1
    )


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description="Check stereochemistry")
    parser.add_argument("--smiles", type=str, help="SMILES string (optional)")
    parser.add_argument(
        "--use-legacy",
        action="store_true",
        help="Use legacy stereochemistry perception (default: False)",
    )
    args = parser.parse_args()

    if args.smiles:
        logger.info(
            f"{args.smiles}: {check_missing_stereochemistry(args.smiles, args.use_legacy)}",
        )
    else:
        for smiles in [
            "CCOC(=O)C=C(CC(=O)O)C(=O)O",
            "C[C@H](CN1C=NC2=C1N=CN=C2N)OCP(=O)(O)O",
        ]:
            logger.info(
                f"{smiles}: {check_missing_stereochemistry(smiles, args.use_legacy)}",
            )
