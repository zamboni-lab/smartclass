# Architecture

## Overview

smartclass is a Python package for classifying chemical structures using SMARTS
(SMILES Arbitrary Target Specification) patterns against chemical class
definitions sourced from Wikidata.

## Data Flow

```
Input SMILES/InChI
  → convert_smiles_to_mol()   (rdkit)
  → substructure search       (rdkit SubstructMatch / FilterCatalog)
  → BFS hierarchy traversal   (bfs_search_classes_generator.py)
  → MatchResult list          (class_id, matched atoms/bonds, etc.)
  → export_results()          (TSV/CSV)
```

## Package Structure

### `smartclass/chem/` --- Chemical operations

- **`classification/`** --- Core substructure search and BFS hierarchy
  traversal:
  - `search_classes.py` --- main entry point for `search_classes()`
  - `improve_class_hierarchy.py` --- infer and refine `P279` class-to-superclass
    links
  - `bfs_search_classes_generator.py` --- BFS traversal of class hierarchies
  - `search_class.py` --- per-class substructure matching
  - `check_classification.py` --- MCS validation utilities
  - `get_class_structures.py` --- class-to-SMARTS mapping builder

- **`conversion/`** --- 19 modules for format conversion:
  - SMILES ↔ InChI ↔ MOL ↔ SMARTS ↔ formula/mass (`ExactMolWt` / `MolWt`)
  - Focused single-purpose conversion functions

- **`helpers/`** --- Stereochemistry, standardization, enumeration:
  - `canonicalize_smarts.py`, `check_layers_from_inchi.py`,
    `check_missing_stereochemistry.py`, `check_mol.py`,
    `enumerate_structures.py`, `fix_inchi_tautomerization.py`,
    `get_num_atoms_bonds.py`, `get_num_matched_atoms_bonds.py`,
    `remove_layers_from_inchi.py`, `standardize.py`

- **`similarity/`** --- MCS, MCES, structural similarity:
  - `calculate_mcs.py` --- Maximum Common Substructure
  - `calculate_myopic_mces.py` --- Myopic MCES distance (`COIN_CMD`)
  - `calculate_structural_similarity.py` --- RDKit Rascal MCES
  - `measure_mhfp.py` --- commented-out stub

- **`complexity/`** --- (stub, empty `__init__.py`)

### `smartclass/io/` --- File I/O

- `load_pkg_*` modules for bundled package data (TSV, JSON, mappings)
- `load_external_classes_file.py` --- load TSV/CSV classes from external files
- `export_results.py` --- write results to TSV/CSV
- `export_dict_to_json.py` --- write dict/list to JSON

### `smartclass/resources/` --- External data sources

- **wikidata/** --- SPARQL queries and result transforms
  - `query_wikidata.py` --- SPARQL query execution
  - `transforms/` --- 17 transform modules + shared `_mass.py` helper (emits
    `S887` plus heuristic source keys `s233`/`s2017`/`s234`/`s235`/`s8533`)
- **chebi/** --- Chemical Entities of Biological Interest extraction
- **chembl/** --- ChEMBL database download and fingerprint generation
- **chemont/** --- Chemical Ontology hierarchy
- **lotus/** --- Natural products from LOTUS

### `smartclass/helpers/` --- Utility functions

- `combine_csv_files.py`, `split_csv.py` --- CSV/TSV manipulation
- `convert_chemical_formula.py` --- Unicode subscript/superscript formatting
- `get_request.py` --- HTTP requests with retry/backoff and QLever fallback
- `read_query.py` --- SPARQL query file/URL loading
- `sample_list.py`, `download_file_if_not_exists.py`,
  `get_exact_relationships.py`

### `smartclass/data/` --- Bundled data

- `classes_smarts.tsv` --- chemical classes with SMARTS/CXSMARTS patterns
- `mia_smarts.tsv` --- Monoterpene Indole Alkaloid substructures
- `chemontids__wdids.tsv` --- ChEMONT↔Wikidata ID mappings
- `existing_classes.json`, `existing_classified_datasets.json`
- `bitter_smiles.tsv` --- test data
- `queries/` --- 45 SPARQL query templates (`.rq` files, including
  `functional_groups_*.rq` and `classes_general_formula.rq`)

## CLI Architecture

The CLI (`smartclass/cli.py`) is built with Click and organized as a group with
7 subcommands:

  | Command                     | Purpose                                                             |
  | ---------                   | ---------                                                           |
  | `querywikidata`             | Run SPARQL queries against Wikidata (`--include-functional-groups`) |
  | `searchclasses`             | Classify SMILES against SMARTS-based classes (`--output-suffix`)    |
  | `searchclasses-all-sources` | Classify against SMARTS + SMILES + CXSMILES (`--output-suffix`)     |
  | `improveclasshierarchy`     | Infer and refine `P279` class-to-superclass links                   |
  | `combinecsvfiles`           | Merge CSV/TSV files                                                 |
  | `getlatestchembl`           | Download/process ChEMBL database                                    |
  | `loadpkgdata`               | Display bundled package data                                        |

**Important:** `-v`/`--verbose` is a group-level option. Place it BEFORE the
subcommand: `smartclass -v searchclasses ...`, not
`smartclass searchclasses ... -v`.

## Testing

- Framework: pytest (test classes use `unittest.TestCase`, run via pytest)
- Test files: 15 in `tests/` (`test_boundaries`, `test_classification`,
  `test_cli`, `test_config`, `test_conversions`, `test_exceptions`,
  `test_get_request`, `test_helpers`, `test_improve_class_hierarchy`, `test_io`,
  `test_logging`, `test_mass_and_wikidata_transforms`, `test_resources`,
  `test_similarity`, `test_version`)

## Tooling

  | Tool       | Purpose                          | Command                                                                 |
  | ------     | ---------                        | ---------                                                               |
  | uv         | Dependency management + build    | `uv sync`, `uv run ...`                                                 |
  | ruff       | Lint + format                    | `uv run prek run ruff-check --all-files`                                |
  | ty         | Type checker                     | `uv run prek run ty-check --all-files`                                  |
  | prek       | Pre-commit hooks                 | `uv run prek run --all-files`                                           |
  | pytest     | Tests                            | `uv run pytest tests/`                                                  |
  | mutmut     | Mutation testing                 | `POLARS_MAX_THREADS=1 uv run --with mutmut mutmut run --max-children 4` |
  | great-docs | Documentation                    | `uv run great-docs build`                                               |
  | zizmor     | GitHub workflow security scanner | (via prek)                                                              |
