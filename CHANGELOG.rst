Change Log
==========
All notable changes to this project will be documented in this file.

The format is based on `Keep a Changelog <http://keepachangelog.com/>`_
and this project adheres to `Semantic Versioning <http://semver.org/>`_

0.1.0 - 2026-12-22
------------------
Added
~~~~~
- Rounded Wikidata monoisotopic exact mass (6 decimals) and average molecular weight (3 decimals) helpers and transforms with ``P1013 = Q3297559`` qualifier support.
- ``transform_smiles_to_average_mass`` and ``transform_inchi_to_average_mass`` CLI transforms.
- Zamboni Lab branded ``smartclass`` icon and horizontal lockup assets (light & dark SVG/PNG).
- ``--separator`` on ``combinecsvfiles`` and ``--output-dir`` / ``--no-export`` on ``searchclasses``.

Fixed
~~~~~
- Protected valid average-mass, non-Dalton, and non-monoisotopic-qualified Wikidata ``P2067`` statements during mass maintenance updates, while preserving exact removal literals.
- Fixed ``maintenance_no_smiles_isomeric_no_mass.rq`` projection, ``*_no_ref.rq`` variable names, ``classes_taxonomy.rq`` QLever compatibility, ``classes_smiles_canonical.rq`` prefix, and ``maintenance_formula_malformed.rq`` constraint query.
- Fixed ``convert_smarts_to_mol`` sanitization of SMARTS queries, activated CXSMARTS generic matchers, and aligned ``search_class`` with ``SubstructMatchParameters`` and ``SubstructLibrary``.
- Fixed ``fix_inchi_tautomerization`` SMARTS negation precedence and hydrogen-preserving tautomer reactions.
- Fixed terminal InChI layer regexes, ``check_smiles_isomeric`` backslash matching, ``check_smiles_contains_no_isotope``, ``convert_chemical_formula``, ``load_json_from_url``, ``export_results`` heterogeneous keys, ``extract_chebi`` multi-parent/``[Typedef]`` handling, ``match_chebi`` row orientation, and packaging/CI/docs issues.

0.0.1 - 2023-10-01
------------------
Added
~~~~~
- Initial version
