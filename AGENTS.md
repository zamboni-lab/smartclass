# AGENTS.md --- smartclass development guide for AI coding agents

smartclass classifies chemical structures using SMARTS patterns against
Wikidata-sourced chemical classes.

## Stack

- Python ≥3.12 · uv · Click · rdkit · polars · pytest · ruff · ty · great-docs

## Quick start

```sh
uv sync                        # install all dependencies
uv run smartclass --help       # list CLI subcommands
```

## Verify changes (run both)

```sh
uv run prek run --all-files    # lint + format + type-check + security
uv run pytest tests/ -x        # run full unit test suite
```

Mutation testing (optional, slow):

```sh
POLARS_MAX_THREADS=1 uv run --with mutmut mutmut run --max-children 4
```

Single-file test: `uv run pytest tests/test_conversions.py -v`

## Project layout

```
smartclass/                  # source package
├── chem/                    # chemical operations
│   ├── classification/      # core: search_classes.py, bfs_search_classes_generator.py
│   ├── conversion/          # SMILES↔InChI↔MOL↔SMARTS↔formula/mass (19 modules)
│   ├── helpers/             # stereochemistry, standardization, structure enumeration
│   ├── similarity/          # MCS, MCES, structural similarity
│   └── complexity/          # (stub)
├── io/                      # file I/O: TSV/CSV/JSON, package data loading, results export
├── helpers/                 # utilities: CSV, formula, HTTP requests, logging
├── resources/               # external data: chebi, chembl, chemont, wikidata, lotus
├── data/                    # bundled TSV lookup tables and SPARQL queries (45 .rq files)
├── cli.py                   # Click CLI entry point (7 subcommands)
├── config.py                # configuration (env vars: SMARTCLASS_*)
├── version.py               # VERSION constant
└── __init__.py              # package exports
tests/                       # pytest tests (15 files)
notebooks/                   # standalone scripts + Quarto notebook
scratch/                     # generated data (gitignored)
docs/assets/                 # logo SVG/PNG brand assets (tracked)
docs/ontology_guidelines.md  # ontology modeling notes (Issues #1, #2, #8)
great-docs/                  # generated docs site (gitignored)
```

## CLI commands

  | Command                     | Purpose                                                                 |
  | ---------                   | ---------                                                               |
  | `querywikidata`             | Query Wikidata SPARQL endpoint (supports `--include-functional-groups`) |
  | `searchclasses`             | Classify SMILES against SMARTS-based classes (`--output-suffix`)        |
  | `searchclasses-all-sources` | Classify against SMARTS + SMILES + CXSMILES (`--output-suffix`)         |
  | `improveclasshierarchy`     | Infer and refine `P279` class-to-superclass links                       |
  | `combinecsvfiles`           | Combine multiple CSV/TSV files                                          |
  | `getlatestchembl`           | Download and process latest ChEMBL database                             |
  | `loadpkgdata`               | Load and display bundled package data                                   |

CLI convention: `-v`/`--verbose` is a **group-level** option --- place it BEFORE
the subcommand:

```sh
smartclass -v searchclasses -s "CCO" -c classes.tsv
```

## Conventions

- Docstrings: numpy-style (documented in great-docs.yml; not enforced by ruff
  `D` rules)
- Logging: use `smartclass.logging.get_logger(__name__)` --- never `print()`
  except in CLI `click.echo()`
- Testing: pytest (tests use `unittest.TestCase` classes, run via pytest runner)
- Type checking: `ty` (not mypy, not pyright --- pyright config in
  pyproject.toml is legacy)
- Version: managed in `pyproject.toml` (`version`) and `smartclass/version.py`
  (`VERSION`)
- Dependencies: `uv` (lockfile: `uv.lock`)

## Environment variables

All configurable via `SMARTCLASS_` prefix (see `smartclass/config.py`):

  | Variable                                  | Default                                                         | Description                  |
  | ----------                                | ---------                                                       | -------------                |
  | `SMARTCLASS_OUTPUT_DIR`                   | `output`                                                        | Output directory             |
  | `SMARTCLASS_CACHE_DIR`                    | `.smartclass_cache`                                             | Cache directory              |
  | `SMARTCLASS_WIKIDATA_ENDPOINT`            | Wikidata SPARQL                                                 | SPARQL endpoint URL          |
  | `SMARTCLASS_QLEVER_ENDPOINT`              | `https://qlever.dev/api/wikidata`                               | Fallback SPARQL endpoint URL |
  | `SMARTCLASS_HTTP_TIMEOUT`                 | `60`                                                            | HTTP timeout (seconds)       |
  | `SMARTCLASS_HTTP_MAX_RETRIES`             | `3`                                                             | Max retries                  |
  | `SMARTCLASS_HTTP_BASE_DELAY`              | `2.0`                                                           | Retry backoff base delay (s) |
  | `SMARTCLASS_CHEMBL_FP_LENGTH`             | `2048`                                                          | ChEMBL fingerprint length    |
  | `SMARTCLASS_CHEMBL_MAX_ATOMS`             | `50`                                                            | Max atoms for ChEMBL mols    |
  | `SMARTCLASS_CHEMBL_REPORT_INTERVAL`       | `50000`                                                         | ChEMBL progress interval     |
  | `SMARTCLASS_CHEMBL_TAUTOMER_FINGERPRINTS` | `true`                                                          | Use tautomer fingerprints    |
  | `SMARTCLASS_MCS_TIMEOUT`                  | `60`                                                            | MCS/MCES timeout (seconds)   |
  | `SMARTCLASS_MCS_THRESHOLD`                | `0.7`                                                           | MCS matching threshold       |
  | `SMARTCLASS_LOG_LEVEL`                    | `INFO`                                                          | Log level                    |
  | `SMARTCLASS_USER_AGENT`                   | `SmartClassBot/1.0 (https://github.com/zamboni-lab/smartclass)` | HTTP User-Agent header       |

## Important paths

- Package data: `smartclass/data/` (TSV tables, SPARQL queries)
- Test data: `smartclass/data/bitter_smiles.tsv`
- Brand assets: `docs/assets/` (light/dark SVG and PNG logos)
- Generated scratch data: `scratch/` (gitignored --- must be generated before
  use)

## Gotchas

- The bundled `smartclass/data/classes_smarts.tsv` uses columns `class_id` and
  `class_smarts`, not the CLI defaults `class` and `structure`. Use
  `--classes-name-id class_id --classes-name-smarts class_smarts`.
- `smartclass/chem/similarity/measure_mhfp.py` is entirely stub code --- do not
  reference it in new code.
- `uv run ty check` is not available directly --- use
  `uv run prek run ty-check --all-files`.
