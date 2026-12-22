"""Download and process the latest ChEMBL data."""

from __future__ import annotations

import pickle
import time

import chembl_downloader
from rdkit import Chem
from rdkit.Chem import rdSubstructLibrary

from smartclass.logging import get_logger
from smartclass.resources.chembl.latest_chembl_paths import latest_chembl_paths

__all__ = [
    "get_latest_chembl",
]

logger = get_logger(__name__)


def get_latest_chembl(
    fp_len: int = 2048,
    max_atoms: int = 50,
    report_interval: int = 50000,
    tautomer_fingerprints: bool = True,
) -> None:
    """Download and process the latest ChEMBL data.

    Parameters
    ----------
    fp_len : int
        Default is 2048.
    max_atoms : int
        Default is 50.
    report_interval : int
        Default is 50000.
    tautomer_fingerprints : bool
        True. Default is True.
    """
    try:
        # Get paths and constants
        version, data_path, lib_path = latest_chembl_paths()

        # Create data list
        data = []

        # Download ChEMBL data and process molecules
        with chembl_downloader.supplier(version=version) as suppl:
            t1 = time.time()
            for i, mol in enumerate(suppl):
                if not ((i + 1) % report_interval):
                    elapsed_time = time.time() - t1
                    logger.debug(
                        f"Processed {i + 1} molecules in {elapsed_time:.1f} seconds",
                    )

                if mol is None or mol.GetNumAtoms() > max_atoms:
                    continue

                fp = Chem.PatternFingerprint(
                    mol,
                    fpSize=fp_len,
                    tautomerFingerprints=tautomer_fingerprints,
                )
                smi = Chem.MolToSmiles(mol)
                data.append((smi, fp))

        # Save data to file
        with open(data_path, "wb") as file:
            pickle.dump(data, file)

        # Create and save the substructure library
        mols = rdSubstructLibrary.CachedTrustedSmilesMolHolder()
        fps = (
            rdSubstructLibrary.TautomerPatternHolder(fp_len)
            if tautomer_fingerprints
            else rdSubstructLibrary.PatternHolder(fp_len)
        )

        for smi, fp in data:
            mols.AddSmiles(smi)
            fps.AddFingerprint(fp)

        library = rdSubstructLibrary.SubstructLibrary(mols, fps)

        elapsed_time = time.time() - t1
        logger.debug(
            f"Processed ChEMBL in {elapsed_time:.2f}s. "
            f"Library has {len(library)} molecules.",
        )

        with open(lib_path, "wb") as file:
            pickle.dump(library, file)
    except Exception:
        logger.exception("Failed to process ChEMBL data")
        raise


if __name__ == "__main__":
    get_latest_chembl()
