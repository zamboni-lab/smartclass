"""Command line interface for :mod:`smartclass`.

Why does this file exist, and why not put this in ``__main__``?
You might be tempted to import things from ``__main__`` later,
but that will cause problems--the code will get executed twice:

- When you run ``python3 -m smartclass`` python will execute ``__main__.py`` as a script.
  That means there won't be any ``smartclass.__main__`` in ``sys.modules``.
- When you import ``__main__`` it will get executed again (as a module) because
  there's no ``smartclass.__main__`` in ``sys.modules``.

.. seealso:: https://click.palletsprojects.com/en/8.1.x/setuptools/#setuptools-integration
"""

from __future__ import annotations

import importlib.resources
import os
from pathlib import Path

import click

from smartclass.config import get_config
from smartclass.logging import configure_logging, get_logger
from smartclass.resources.wikidata.query_wikidata import TRANSFORM_FUNCTIONS
from smartclass.resources.wikidata.transforms._mass import (
    HEURISTIC_ISOMERIC_SMILES_QID,
    HEURISTIC_SMARTS_QID,
    HEURISTIC_SMILES_QID,
)

__all__ = [
    "main",
]

logger = get_logger(__name__)

# Default values as constants for maintainability
DEFAULT_ID_COLUMN = "class"
DEFAULT_SMARTS_COLUMN = "structure"
DEFAULT_WIKIDATA_ENDPOINT = "https://query.wikidata.org/sparql"
DEFAULT_CLASS_FILE_SMARTS = Path("scratch/wikidata_classes_smarts.tsv")
DEFAULT_CLASS_FILE_SMILES = Path("scratch/wikidata_classes_smiles_canonical.tsv")
DEFAULT_CLASS_FILE_CXSMILES = Path("scratch/wikidata_classes_cxsmiles.tsv")
DEFAULT_CLASS_FILE_SMILES_ISOMERIC = Path(
    "scratch/wikidata_classes_smiles_isomeric.tsv",
)
PATTERN_SOURCE_HEURISTICS: dict[str, str | None] = {
    "smarts": HEURISTIC_SMARTS_QID,
    "smiles": HEURISTIC_SMILES_QID,
    "smiles_isomeric": HEURISTIC_ISOMERIC_SMILES_QID,
    "cxsmiles": None,
}
DEFAULT_CLASS_QUERY_BATCH: tuple[tuple[str, Path], ...] = (
    ("classes_cxsmiles.rq", Path("scratch/wikidata_classes_cxsmiles.tsv")),
    ("classes_smarts.rq", Path("scratch/wikidata_classes_smarts.tsv")),
    (
        "classes_smiles_canonical.rq",
        Path("scratch/wikidata_classes_smiles_canonical.tsv"),
    ),
    (
        "classes_smiles_isomeric.rq",
        Path("scratch/wikidata_classes_smiles_isomeric.tsv"),
    ),
    ("classes_taxonomy.rq", Path("scratch/wikidata_classes_taxonomy.tsv")),
)
DEFAULT_FUNCTIONAL_GROUP_QUERY_BATCH: tuple[tuple[str, Path], ...] = (
    (
        "functional_groups_cxsmiles.rq",
        Path("scratch/wikidata_functional_groups_cxsmiles.tsv"),
    ),
    (
        "functional_groups_smarts.rq",
        Path("scratch/wikidata_functional_groups_smarts.tsv"),
    ),
    (
        "functional_groups_smiles_canonical.rq",
        Path("scratch/wikidata_functional_groups_smiles_canonical.tsv"),
    ),
    (
        "functional_groups_smiles_isomeric.rq",
        Path("scratch/wikidata_functional_groups_smiles_isomeric.tsv"),
    ),
    (
        "functional_groups_taxonomy.rq",
        Path("scratch/wikidata_functional_groups_taxonomy.tsv"),
    ),
)


def _report_export(n_rows: int, output: Path) -> None:
    """Tell whether a query produced an output file."""
    click.echo(f"Results saved to: {output}" if n_rows else f"No results for: {output}")


@click.group()
@click.version_option(prog_name="smartclass")
@click.option(
    "-v",
    "--verbose",
    count=True,
    help="Increase verbosity (-v for INFO, -vv for DEBUG).",
)
def main(verbose: int) -> None:
    """Smartclass - Classify chemical structures using SMARTS patterns.

    A tool for classifying chemical structures against SMARTS-based
    chemical class definitions from Wikidata or custom sources.

    \b
    Examples:
        # Classify a single molecule
        smartclass searchclasses -s "CCO" -c classes.tsv
        # Query Wikidata for chemical classes
        smartclass querywikidata -q query.rq -o output.tsv
    """
    if verbose >= 2:
        level = "DEBUG"
    elif verbose == 1:
        level = "INFO"
    elif os.environ.get("SMARTCLASS_LOG_LEVEL"):
        level = get_config().log_level
    else:
        level = "WARNING"
    configure_logging(level=level, force=True)


@main.command()
@click.option(
    "-i",
    "--input-file",
    type=click.Path(exists=True, path_type=Path),
    help="Input CSV/TSV file(s) to combine.",
    multiple=True,
    required=True,
)
@click.option(
    "-o",
    "--output",
    type=click.Path(path_type=Path),
    help="Output file path.",
    required=True,
)
@click.option(
    "--separator",
    type=str,
    default=None,
    help="Field separator (inferred from file extension when omitted).",
)
def combinecsvfiles(
    input_file: tuple[Path, ...],
    output: Path,
    separator: str | None,
) -> None:
    """Combine multiple CSV/TSV files into one.

    Merges rows from multiple input files.
    """
    from smartclass.helpers import combine_csv_files

    combine_csv_files(
        [str(path) for path in input_file],
        str(output),
        separator=separator,
    )
    click.echo(f"Combined {len(input_file)} files -> {output}")


@main.command()
@click.option(
    "-f",
    "--fp-len",
    type=click.IntRange(min=1),
    default=None,
    help="Fingerprint length for molecular fingerprints (defaults to config).",
)
@click.option(
    "-m",
    "--max-atoms",
    type=click.IntRange(min=1),
    default=None,
    help="Maximum number of atoms in molecules to process (defaults to config).",
)
@click.option(
    "-r",
    "--report-interval",
    type=click.IntRange(min=1),
    default=None,
    help="Progress reporting interval (defaults to config).",
)
@click.option(
    "-t",
    "--tautomer-fingerprints/--no-tautomer-fingerprints",
    default=None,
    help="Include tautomer fingerprints in output (defaults to config).",
)
def getlatestchembl(
    fp_len: int | None,
    max_atoms: int | None,
    report_interval: int | None,
    tautomer_fingerprints: bool | None,
) -> None:
    """Download and process the latest ChEMBL database.

    Generates fingerprints for molecules in ChEMBL for use in
    classification and similarity searches.
    """
    from smartclass.resources.chembl import get_latest_chembl

    cfg = get_config()
    click.echo("Downloading and processing ChEMBL...")
    get_latest_chembl(
        fp_len=fp_len if fp_len is not None else cfg.chembl_fp_length,
        max_atoms=max_atoms if max_atoms is not None else cfg.chembl_max_atoms,
        report_interval=(
            report_interval
            if report_interval is not None
            else cfg.chembl_report_interval
        ),
        tautomer_fingerprints=(
            tautomer_fingerprints
            if tautomer_fingerprints is not None
            else cfg.chembl_tautomer_fingerprints
        ),
    )
    click.echo("ChEMBL processing complete.")


@main.command()
def loadpkgdata() -> None:
    """Load and display bundled package data.

    Shows the chemical classes, mappings, and MIA data included
    with the smartclass package.
    """
    from smartclass.io import load_pkg_data

    classes, mappings, mia = load_pkg_data()
    click.echo("=== Chemical Classes ===")
    click.echo(classes)
    click.echo("\n=== Mappings ===")
    click.echo(mappings)
    click.echo("\n=== MIA Data ===")
    click.echo(mia)


@main.command()
@click.option(
    "-q",
    "--query",
    type=click.Path(path_type=Path),
    default=None,
    help=(
        "Path to SPARQL query file (.rq). Omit both --query and --output "
        "to run the default class query batch."
    ),
)
@click.option(
    "-o",
    "--output",
    type=click.Path(path_type=Path),
    default=None,
    help=(
        "Output file path (CSV or TSV based on extension). Must be paired "
        "with --query; omit both to run the default class query batch."
    ),
)
@click.option(
    "-r",
    "--remove-prefix/--keep-prefix",
    "remove_prefix",
    default=True,
    help="Remove Wikidata entity prefix from results.",
)
@click.option(
    "-t",
    "--transform",
    type=click.Choice(
        sorted(TRANSFORM_FUNCTIONS),
        case_sensitive=False,
    ),
    help="Apply a transformation to query results (single-query mode only).",
)
@click.option(
    "-u",
    "--url",
    type=str,
    default=None,
    show_default=DEFAULT_WIKIDATA_ENDPOINT,
    help="SPARQL endpoint URL.",
)
@click.option(
    "--include-functional-groups",
    is_flag=True,
    default=False,
    help=(
        "Also execute functional/chemical group queries when running the "
        "default batch mode."
    ),
)
def querywikidata(
    query: Path | None,
    output: Path | None,
    remove_prefix: bool,
    transform: str | None,
    url: str | None,
    include_functional_groups: bool,
) -> None:
    """Query Wikidata using SPARQL and export results.

    Execute a SPARQL query against Wikidata and optionally apply
    chemical transformations to the results.

    \b
    Examples:
        # Get chemical classes with SMARTS
        smartclass querywikidata -q classes_smarts.rq -o classes.tsv
        # Generate InChIKeys from InChI
        smartclass querywikidata -q inchi.rq -t transform_inchi_to_inchikey -o keys.csv
    """
    from smartclass.resources.wikidata import query_wikidata

    resolved_url = url or get_config().wikidata_endpoint

    if query is None and output is None:
        if transform is not None:
            raise click.UsageError(
                "--transform cannot be used with the default batch query; "
                "specify both --query and --output.",
            )
        batch = DEFAULT_CLASS_QUERY_BATCH + (
            DEFAULT_FUNCTIONAL_GROUP_QUERY_BATCH if include_functional_groups else ()
        )
        for query_filename, default_output in batch:
            ref = (
                importlib.resources.files("smartclass.data")
                / "queries"
                / query_filename
            )
            with importlib.resources.as_file(ref) as default_query:
                default_output.parent.mkdir(parents=True, exist_ok=True)
                n_rows = query_wikidata(
                    str(default_query),
                    str(default_output),
                    remove_prefix,
                    None,
                    resolved_url,
                )
            _report_export(n_rows, default_output)
        return

    if include_functional_groups:
        raise click.UsageError(
            "--include-functional-groups can only be used with the default batch "
            "query (omit both --query and --output).",
        )

    if query is None or output is None:
        raise click.UsageError(
            "Provide both --query and --output for single-query mode, "
            "or omit both to run the default batch.",
        )

    if not query.is_file():
        raise click.UsageError(
            f"Query file not found: {query}. Provide --query with a valid .rq file.",
        )

    output.parent.mkdir(parents=True, exist_ok=True)
    n_rows = query_wikidata(
        str(query),
        str(output),
        remove_prefix,
        transform,
        resolved_url,
    )
    _report_export(n_rows, output)


@main.command()
@click.option(
    "-c",
    "--classes-file",
    type=click.Path(exists=True, path_type=Path),
    help="TSV/CSV file with chemical class definitions.",
)
@click.option(
    "-d",
    "--classes-name-id",
    type=str,
    default=DEFAULT_ID_COLUMN,
    show_default=True,
    help="Column name for class identifiers.",
)
@click.option(
    "-e",
    "--classes-name-smarts",
    type=str,
    default=DEFAULT_SMARTS_COLUMN,
    show_default=True,
    help="Column name for SMARTS patterns.",
)
@click.option(
    "-f",
    "--include-hierarchy/--no-hierarchy",
    default=False,
    help="Search classes in hierarchy (BFS) order; matches are unaffected.",
)
@click.option(
    "-i",
    "--input-smiles",
    type=click.Path(exists=True, path_type=Path),
    help="Input file containing SMILES (CSV/TSV with 'smiles' column).",
)
@click.option(
    "-s",
    "--smiles",
    type=str,
    multiple=True,
    help="SMILES string(s) to classify. Can be specified multiple times.",
)
@click.option(
    "-z",
    "--closest-only/--all-matches",
    default=True,
    help="Return only closest matching class per structure.",
)
@click.option(
    "--output-dir",
    type=click.Path(path_type=Path),
    default=None,
    help="Directory for output TSV files.",
)
@click.option(
    "--output-suffix",
    type=str,
    default="",
    help="Optional suffix appended to exported classification TSV filenames.",
)
@click.option(
    "--export/--no-export",
    default=True,
    show_default=True,
    help="Export classification results to TSV files.",
)
def searchclasses(
    classes_file: Path | None,
    classes_name_id: str,
    classes_name_smarts: str,
    closest_only: bool,
    include_hierarchy: bool,
    input_smiles: Path | None,
    smiles: tuple[str, ...],
    output_dir: Path | None,
    output_suffix: str,
    export: bool,
) -> None:
    """Classify chemical structures against SMARTS-based classes.

    Match input SMILES strings against chemical class definitions
    using substructure searching. Results include the matched class
    and the number of atoms and bonds in the class pattern.

    \b
    Examples:
        # Classify a single molecule
        smartclass -v searchclasses -s "CCO" -c classes.tsv
        # Classify molecules from a file
        smartclass searchclasses -i molecules.tsv -c classes.tsv
        # Get all matches, not just closest
        smartclass searchclasses -s "CCO" -c classes.tsv --all-matches
    """
    from smartclass.chem.classification import search_classes

    if not smiles and not input_smiles:
        raise click.UsageError("Must provide either --smiles or --input-smiles")

    results = search_classes(
        classes_file=str(classes_file) if classes_file else None,
        classes_name_id=classes_name_id,
        classes_name_smarts=classes_name_smarts,
        closest_only=closest_only,
        include_hierarchy=include_hierarchy,
        input_smiles=str(input_smiles) if input_smiles else None,
        smiles=list(smiles) if smiles else None,
        export=export,
        output_dir=output_dir,
        output_suffix=output_suffix,
    )

    click.echo(f"Classification complete. Found {len(results)} matches.")
    logger.info(f"Results: {results}")


@main.command(name="searchclasses-all-sources")
@click.option(
    "--classes-smarts-file",
    type=click.Path(exists=True, path_type=Path),
    default=DEFAULT_CLASS_FILE_SMARTS,
    show_default=True,
    help="TSV file with SMARTS-based class definitions.",
)
@click.option(
    "--classes-smiles-file",
    type=click.Path(exists=True, path_type=Path),
    default=DEFAULT_CLASS_FILE_SMILES,
    show_default=True,
    help="TSV file with SMILES-based class definitions.",
)
@click.option(
    "--classes-cxsmiles-file",
    type=click.Path(exists=True, path_type=Path),
    default=DEFAULT_CLASS_FILE_CXSMILES,
    show_default=True,
    help="TSV file with CXSMILES-based class definitions.",
)
@click.option(
    "--classes-smiles-isomeric-file",
    type=click.Path(exists=True, path_type=Path),
    default=None,
    show_default=f"{DEFAULT_CLASS_FILE_SMILES_ISOMERIC} if present",
    help="TSV file with isomeric SMILES-based class definitions.",
)
@click.option(
    "-f",
    "--include-hierarchy/--no-hierarchy",
    default=True,
    help="Search classes in hierarchy (BFS) order; matches are unaffected.",
)
@click.option(
    "-i",
    "--input-smiles",
    type=click.Path(exists=True, path_type=Path),
    help="Input file containing SMILES (CSV/TSV with 'smiles' column).",
)
@click.option(
    "-s",
    "--smiles",
    type=str,
    multiple=True,
    help="SMILES string(s) to classify. Can be specified multiple times.",
)
@click.option(
    "-z",
    "--closest-only/--all-matches",
    default=False,
    help="Return only closest matching class per structure.",
)
@click.option(
    "--output-dir",
    type=click.Path(path_type=Path),
    default=None,
    help="Directory for combined output files.",
)
@click.option(
    "--output-suffix",
    type=str,
    default="",
    help="Optional suffix appended to exported classification TSV filenames.",
)
def searchclasses_all_sources(
    classes_smarts_file: Path,
    classes_smiles_file: Path,
    classes_cxsmiles_file: Path,
    classes_smiles_isomeric_file: Path | None,
    closest_only: bool,
    include_hierarchy: bool,
    input_smiles: Path | None,
    smiles: tuple[str, ...],
    output_dir: Path | None,
    output_suffix: str,
) -> None:
    """Classify structures against SMARTS, SMILES, and CXSMILES class sources.

    Runs one classification pass per source and combines the results,
    adding a ``class_source`` field (``smarts``, ``smiles``, ``cxsmiles``,
    ``smiles_isomeric``).
    """
    from smartclass.chem.classification.search_classes import (
        _filter_closest_matches,
        export_classification_results,
        search_classes,
    )

    if not smiles and not input_smiles:
        raise click.UsageError("Must provide either --smiles or --input-smiles")

    class_sources: list[tuple[str, Path, str, str]] = [
        ("smarts", classes_smarts_file, "class", "structure"),
        ("smiles", classes_smiles_file, "class", "structure"),
        ("cxsmiles", classes_cxsmiles_file, "class", "structure"),
    ]
    isomeric_file = classes_smiles_isomeric_file or DEFAULT_CLASS_FILE_SMILES_ISOMERIC
    if isomeric_file.exists():
        class_sources.append(("smiles_isomeric", isomeric_file, "class", "structure"))
    else:
        click.echo(f"Isomeric SMILES classes not searched: {isomeric_file} not found")

    combined_results: list[dict] = []
    for source_name, class_file, id_col, structure_col in class_sources:
        click.echo(f"Running classification for source: {source_name} ({class_file})")
        source_results = search_classes(
            classes_file=str(class_file),
            classes_name_id=id_col,
            classes_name_smarts=structure_col,
            closest_only=closest_only,
            include_hierarchy=include_hierarchy,
            input_smiles=str(input_smiles) if input_smiles else None,
            smiles=list(smiles) if smiles else None,
            export=False,
        )
        for result in source_results:
            result["class_source"] = source_name
        combined_results.extend(source_results)

    if closest_only:
        combined_results = _filter_closest_matches(combined_results)

    export_classification_results(
        results=combined_results,
        output_dir=output_dir,
        prefix="results_all_sources",
        suffix=output_suffix,
    )

    click.echo(
        "Classification complete. "
        f"Found {len(combined_results)} combined matches across all class sources.",
    )


@main.command()
@click.option(
    "-c",
    "--classes-file",
    type=click.Path(exists=True, path_type=Path),
    default=None,
    help="TSV/CSV file with chemical class definitions.",
)
@click.option(
    "-d",
    "--classes-name-id",
    type=str,
    default=DEFAULT_ID_COLUMN,
    show_default=True,
    help="Column name for class identifiers.",
)
@click.option(
    "-e",
    "--classes-name-smarts",
    type=str,
    default=DEFAULT_SMARTS_COLUMN,
    show_default=True,
    help="Column name for SMARTS/SMILES/CXSMILES patterns.",
)
@click.option(
    "--pattern-source",
    type=click.Choice(list(PATTERN_SOURCE_HEURISTICS)),
    default="smarts",
    show_default=True,
    help="Notation of the class patterns, cited as reference in QuickStatements.",
)
@click.option(
    "-t",
    "--taxonomy-file",
    type=click.Path(exists=True, path_type=Path),
    default=None,
    help="Optional TSV/CSV taxonomy file with 'class' and 'parent' columns.",
)
@click.option(
    "-z",
    "--closest-only/--all-matches",
    default=True,
    help="Keep only the closest matching superclass(es) per subclass.",
)
@click.option(
    "--exclude-reciprocal/--allow-reciprocal",
    default=True,
    help="Exclude mutual matches where superclass also matches subclass.",
)
@click.option(
    "--skip-existing/--include-existing",
    default=True,
    help="Skip links already present in --taxonomy-file.",
)
@click.option(
    "--output-dir",
    type=click.Path(path_type=Path),
    default=None,
    help="Directory for exported hierarchy matches and QuickStatements CSV.",
)
@click.option(
    "--output-suffix",
    type=str,
    default="",
    help="Optional suffix appended to exported hierarchy filenames.",
)
@click.option(
    "--export/--no-export",
    default=True,
    show_default=True,
    help="Export match table TSV and QuickStatements CSV files.",
)
def improveclasshierarchy(
    classes_file: Path | None,
    classes_name_id: str,
    classes_name_smarts: str,
    pattern_source: str,
    taxonomy_file: Path | None,
    closest_only: bool,
    exclude_reciprocal: bool,
    skip_existing: bool,
    output_dir: Path | None,
    output_suffix: str,
    export: bool,
) -> None:
    """Infer and refine P279 subclass-of links between chemical classes."""
    from smartclass.chem.classification import improve_class_hierarchy

    matches = improve_class_hierarchy(
        classes_file=str(classes_file) if classes_file else None,
        classes_name_id=classes_name_id,
        classes_name_smarts=classes_name_smarts,
        taxonomy_file=str(taxonomy_file) if taxonomy_file else None,
        closest_only=closest_only,
        exclude_reciprocal=exclude_reciprocal,
        skip_existing=skip_existing,
        heuristic_qid=PATTERN_SOURCE_HEURISTICS[pattern_source],
        export=export,
        output_dir=output_dir,
        output_suffix=output_suffix,
    )
    click.echo(f"Class hierarchy inference complete. Found {len(matches)} links.")


if __name__ == "__main__":
    main()
