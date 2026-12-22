"""External data source loaders (ChEBI, ChEMBL, ChemOnt, LOTUS, Wikidata)."""

from __future__ import annotations

from smartclass.resources.chebi.extract_chebi import extract_chebi
from smartclass.resources.chebi.get_chebi import get_chebi
from smartclass.resources.chebi.match_chebi import match_chebi
from smartclass.resources.chembl import (
    get_latest_chembl,
    latest_chembl_paths,
    load_latest_chembl,
)
from smartclass.resources.chemont import get_chemont
from smartclass.resources.get_existing_classes import get_existing_classes
from smartclass.resources.get_existing_classified_datasets import (
    get_existing_classified_datasets,
)
from smartclass.resources.lotus import extract_lotus_smiles
from smartclass.resources.wikidata import query_wikidata, transforms

__all__ = [
    "extract_chebi",
    "extract_lotus_smiles",
    "get_chebi",
    "get_chemont",
    "get_existing_classes",
    "get_existing_classified_datasets",
    "get_latest_chembl",
    "latest_chembl_paths",
    "load_latest_chembl",
    "match_chebi",
    "query_wikidata",
    "transforms",
]
