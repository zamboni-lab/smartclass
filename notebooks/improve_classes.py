from __future__ import annotations

import polars as pl
from rdkit import Chem

from smartclass.chem.conversion.convert_smiles_to_canonical_smiles import (
    convert_smiles_to_canonical_smiles,
)
from smartclass.chem.helpers.remove_layers_from_inchi import remove_layers_from_inchi
from smartclass.logging import get_logger

logger = get_logger(__name__)

WIKIDATA_PREFIX = "http://www.wikidata.org/entity/"


def match_smiles(smiles_1: str, smiles_2: str) -> bool:
    """Return True if ``smiles_2`` matches ``smiles_1`` with chirality enabled."""
    mol_1 = Chem.MolFromSmiles(smiles_1)
    mol_2 = Chem.MolFromSmiles(smiles_2)
    if mol_1 is not None and mol_2 is not None:
        return mol_1.HasSubstructMatch(mol_2, useChirality=True)
    return False


LAYERS = ["b", "t", "m", "s"]

stereoisomers_canonical_df = pl.read_csv(
    "scratch/wikidata_stereoisomers_smiles_canonical_inchi.tsv",
    separator="\t",
)
stereoisomers_isomeric_df = pl.read_csv(
    "scratch/wikidata_stereoisomers_smiles_isomeric_inchi.tsv",
    separator="\t",
)
tautomers_df = pl.read_csv(
    "scratch/wikidata_chemicals_tautomer_of.tsv",
    separator="\t",
)
chemicals_df = pl.read_csv(
    "scratch/wikidata_chemical_entities_smiles_inchi.tsv",
    separator="\t",
)
classes_df = (
    pl
    .read_csv(
        "scratch/wikidata_chemicals_classes.tsv",
        separator="\t",
    )
    .drop("instance")
    .with_columns(
        pl.col("class").str.strip_prefix(WIKIDATA_PREFIX),
        pl.col("structure").str.strip_prefix(WIKIDATA_PREFIX),
    )
)

# Combine stereoisomers and chemical entity datasets
stereoisomers_canonical_df = stereoisomers_canonical_df.select(
    sorted(stereoisomers_canonical_df.columns),
)
stereoisomers_isomeric_df = stereoisomers_isomeric_df.select(
    sorted(stereoisomers_isomeric_df.columns),
)
chemicals_df = chemicals_df.select(sorted(chemicals_df.columns))

stereoisomers_df = pl.concat(
    [stereoisomers_canonical_df, stereoisomers_isomeric_df],
    rechunk=True,
).unique()
chemicals_df = pl.concat(
    [chemicals_df, stereoisomers_isomeric_df],
    rechunk=True,
).unique()

# Strip stereo layers from InChIs and normalize entity IDs
stereoisomers_df = stereoisomers_df.with_columns(
    pl.col("structure").str.strip_prefix(WIKIDATA_PREFIX),
    pl
    .col("inchi")
    .map_elements(
        lambda x: remove_layers_from_inchi(x, layers=LAYERS),
        return_dtype=pl.String,
    )
    .alias("inchi_no_stereo"),
    pl
    .col("smiles")
    .map_elements(convert_smiles_to_canonical_smiles, return_dtype=pl.String)
    .alias("canonical_smiles"),
).drop("inchi")

chemicals_df = chemicals_df.with_columns(
    pl.col("structure").str.strip_prefix(WIKIDATA_PREFIX),
    pl
    .col("inchi")
    .map_elements(
        lambda x: remove_layers_from_inchi(x, layers=LAYERS),
        return_dtype=pl.String,
    )
    .alias("inchi_no_stereo"),
    pl
    .col("smiles")
    .map_elements(convert_smiles_to_canonical_smiles, return_dtype=pl.String)
    .alias("canonical_smiles"),
).drop("inchi")

# Match chemical entities against stereoisomer groups sharing the flat skeleton
merged_df = chemicals_df.join(
    stereoisomers_df,
    on="inchi_no_stereo",
    how="inner",
).drop("inchi_no_stereo")

# Exclude known tautomer pairs in either direction
tautomer_pairs = pl.concat([
    tautomers_df.select(
        pl.col("structure_1").str.strip_prefix(WIKIDATA_PREFIX).alias("structure"),
        pl
        .col("structure_2")
        .str.strip_prefix(WIKIDATA_PREFIX)
        .alias("structure_right"),
    ),
    tautomers_df.select(
        pl.col("structure_2").str.strip_prefix(WIKIDATA_PREFIX).alias("structure"),
        pl
        .col("structure_1")
        .str.strip_prefix(WIKIDATA_PREFIX)
        .alias("structure_right"),
    ),
]).unique()

merged_df = merged_df.join(
    tautomer_pairs,
    on=["structure", "structure_right"],
    how="anti",
)

# Require distinct structures and chiral substructure match (preventing reciprocal cycles)
merged_df = (
    merged_df
    .filter(pl.col("structure") != pl.col("structure_right"))
    .filter(pl.col("canonical_smiles") != pl.col("canonical_smiles_right"))
    .with_columns(
        pl
        .struct(["smiles", "smiles_right"])
        .map_elements(
            lambda cols: match_smiles(cols["smiles"], cols["smiles_right"]),
            return_dtype=pl.Boolean,
        )
        .alias("match"),
    )
    .filter(pl.col("match"))
    .drop(
        "match",
        "smiles",
        "smiles_right",
        "canonical_smiles",
        "canonical_smiles_right",
    )
)

# Join with class annotations
final_merged_df = merged_df.join(
    classes_df,
    on="structure",
    how="inner",
).join(
    classes_df,
    left_on="structure_right",
    right_on="structure",
    how="inner",
)

matched_classes_df = (
    final_merged_df
    .filter(
        (pl.col("class_right") == pl.col("class"))
        & (pl.col("class") != "Q11173")
        & (pl.col("structure") != pl.col("structure_right")),
    )
    .select([
        pl.col("structure").alias("qid"),
        pl.col("structure_right").alias("P279"),
        pl.lit("Q113907573").alias("S887"),
        pl.col("class").alias("-P279"),
    ])
    .unique()
)

matched_classes_df_2 = (
    final_merged_df
    .filter(
        (pl.col("class") == "Q11173")
        & (pl.col("structure") != pl.col("structure_right")),
    )
    .select([
        pl.col("structure").alias("qid"),
        pl.col("structure_right").alias("P279"),
        pl.lit("Q113907573").alias("S887"),
        pl.col("class").alias("-P279"),
    ])
    .unique()
)

logger.info("matched_classes_df: %s rows", len(matched_classes_df))
logger.info("matched_classes_df_2: %s rows", len(matched_classes_df_2))
matched_classes_df.write_csv("scratch/maintenance_improve_subclasses.csv")
matched_classes_df_2.write_csv("scratch/maintenance_improve_subclasses_2.csv")
