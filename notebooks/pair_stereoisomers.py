from __future__ import annotations

import polars as pl

from smartclass.chem.helpers.check_layers_from_inchi import check_layers_from_inchi
from smartclass.chem.helpers.remove_layers_from_inchi import remove_layers_from_inchi
from smartclass.logging import get_logger

logger = get_logger(__name__)

WIKIDATA_PREFIX = "http://www.wikidata.org/entity/"
LAYERS = ["b", "t", "m", "s"]

stereo_df = pl.read_csv(
    "scratch/wikidata_chemicals_stereoisomer_of.tsv",
    separator="\t",
).select([
    pl.col("structure_1").str.strip_prefix(WIKIDATA_PREFIX).alias("structure"),
    pl.col("structure_2").str.strip_prefix(WIKIDATA_PREFIX).alias("structure_right"),
])

inchis_df = pl.read_csv(
    "scratch/wikidata_chemical_entities_inchis.tsv",
    separator="\t",
).with_columns(
    pl.col("structure").str.strip_prefix(WIKIDATA_PREFIX),
)

# Keep only InChIs that contain stereochemical layers
inchis_df = inchis_df.filter(
    pl.col("inchi").map_elements(
        lambda x: check_layers_from_inchi(x, layers=LAYERS),
        return_dtype=pl.Boolean,
    ),
)

inchis_df = inchis_df.with_columns(
    pl
    .col("inchi")
    .map_elements(
        lambda x: remove_layers_from_inchi(x, layers=LAYERS),
        return_dtype=pl.String,
    )
    .alias("inchi_no_stereo"),
)

# Self-join on skeleton, requiring distinct QIDs AND distinct stereochemical InChIs
merged_df = inchis_df.join(
    inchis_df.clone(),
    on=["inchi_no_stereo"],
    suffix="_right",
).filter(
    (pl.col("structure") != pl.col("structure_right"))
    & (pl.col("inchi") != pl.col("inchi_right")),
)

add_df = (
    merged_df
    .join(stereo_df, on=["structure", "structure_right"], how="anti")
    .select([
        pl.col("structure").alias("qid"),
        pl.col("structure_right").alias("P3364"),
        pl.lit("Q123137214").alias("S887"),
    ])
    .unique()
)

# Only propose removals when BOTH items have known stereo InChIs in inchis_df
known_structures = inchis_df.select("structure").unique()
comparable_stereo_df = stereo_df.join(
    known_structures,
    on="structure",
    how="semi",
).join(
    known_structures,
    left_on="structure_right",
    right_on="structure",
    how="semi",
)

remove_df = (
    comparable_stereo_df
    .join(merged_df, on=["structure", "structure_right"], how="anti")
    .filter(pl.col("structure") != pl.col("structure_right"))
    .select([
        pl.col("structure").alias("qid"),
        pl.col("structure_right").alias("-P3364"),
    ])
    .unique()
)

logger.info("add_df: %s rows, remove_df: %s rows", len(add_df), len(remove_df))
add_df.write_csv("scratch/maintenance_pair_stereoisomers_add.csv")
remove_df.write_csv("scratch/maintenance_pair_stereoisomers_remove.csv")
