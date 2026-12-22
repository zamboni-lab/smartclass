from __future__ import annotations

import polars as pl

from smartclass.logging import get_logger

logger = get_logger(__name__)

WIKIDATA_PREFIX = "http://www.wikidata.org/entity/"

file_inchis = "scratch/wikidata_chemical_entities_inchis.tsv"
file_inchikeys = "scratch/wikidata_chemicals_inchikeys.tsv"
file_classes = "scratch/wikidata_chemicals_classes.tsv"

df_inchis = pl.read_csv(file_inchis, separator="\t").with_columns(
    pl.col("structure").str.strip_prefix(WIKIDATA_PREFIX),
)
df_inchikeys = pl.read_csv(file_inchikeys, separator="\t").with_columns(
    pl.col("structure").str.strip_prefix(WIKIDATA_PREFIX),
)
df_subclass = (
    pl
    .read_csv(file_classes, separator="\t")
    .drop("instance")
    .with_columns(
        pl.col("structure").str.strip_prefix(WIKIDATA_PREFIX),
        pl.col("class").str.strip_prefix(WIKIDATA_PREFIX),
    )
)

# Filter out isotopically labeled compounds
df_inchis_filtered = df_inchis.filter(~pl.col("inchi").str.contains("/i")).drop("inchi")

df_inchikeys = df_inchikeys.with_columns([
    pl.col("inchikey").str.slice(0, 14).alias("short_inchikey"),
    pl.col("inchikey").str.slice(-1, 1).alias("charge_state"),
])

# Self-join on connectivity block and matching protonation state
df_joined = df_inchikeys.join(
    df_inchikeys,
    on=["short_inchikey", "charge_state"],
    how="inner",
    suffix="_right",
).drop("short_inchikey", "charge_state")

# Match flat connectivity block (UHFFFAOYSA) with differing stereochemical block
df_filtered = (
    df_joined
    .filter(pl.col("inchikey").str.contains("UHFFFAOYSA-"))
    .filter(pl.col("inchikey") != pl.col("inchikey_right"))
    .drop("inchikey", "inchikey_right")
)

df_filtered = df_filtered.join(
    df_inchis_filtered,
    left_on="structure_right",
    right_on="structure",
    how="inner",
)

# Exclude pairs where structure_right is already a subclass of structure
existing_edges = df_subclass.select(
    pl.col("class").alias("structure"),
    pl.col("structure").alias("structure_right"),
).unique()

df_filtered = df_filtered.join(
    existing_edges,
    on=["structure", "structure_right"],
    how="anti",
)

df_filtered = df_filtered.join(
    df_subclass,
    on="structure",
    how="inner",
).join(
    df_subclass,
    left_on="structure_right",
    right_on="structure",
    how="inner",
    suffix="_right",
)

df_1 = (
    df_filtered
    .filter((pl.col("class") == "Q11173") & (pl.col("class_right") != "Q11173"))
    .select([
        pl.col("structure").alias("qid"),
        pl.col("class").alias("-P279"),
        pl.col("class_right").alias("P279"),
    ])
    .with_columns(pl.lit("Q113993940").alias("S887"))
    .filter(pl.col("qid") != pl.col("P279"))
    .unique()
)

df_2 = (
    df_filtered
    .filter(pl.col("class_right") == "Q11173")
    .select([
        pl.col("structure_right").alias("qid"),
        pl.col("class_right").alias("-P279"),
        pl.col("structure").alias("P279"),
    ])
    .with_columns(pl.lit("Q113993940").alias("S887"))
    .filter(pl.col("qid") != pl.col("P279"))
    .unique()
)

logger.info("df_1: %s rows, df_2: %s rows", len(df_1), len(df_2))
df_1.write_csv("scratch/maintenance_improve_subclasses_inchikeys_1.csv")
df_2.write_csv("scratch/maintenance_improve_subclasses_inchikeys_2.csv")
