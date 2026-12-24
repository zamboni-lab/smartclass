"""Infer and refine subclass-of (P279) links between chemical classes."""

from __future__ import annotations

import re
from collections import deque
from functools import cache, lru_cache
from pathlib import Path
from typing import TYPE_CHECKING

from rdkit import Chem
from rdkit.Chem import Atom, Bond, Mol, SubstructMatchParameters

from smartclass.chem.classification.search_classes import (
    _load_classes,
    _normalize_output_suffix,
)
from smartclass.chem.conversion.convert_smarts_to_mol import convert_smarts_to_mol
from smartclass.chem.conversion.convert_smiles_to_mol import convert_smiles_to_mol
from smartclass.chem.helpers.enumerate_structures import enumerate_structures
from smartclass.config import get_config
from smartclass.io import export_results, load_csv_from_path, load_tsv_from_path
from smartclass.logging import get_logger

if TYPE_CHECKING:
    from collections.abc import Mapping, Sequence

__all__ = [
    "build_subclass_quickstatements",
    "classify_classes",
    "improve_class_hierarchy",
    "parse_class_pattern",
]

logger = get_logger(__name__)

_DEFAULT_HEURISTIC_SMARTS_QID = "Q126909370"

_MATCH_PARAMETERS = SubstructMatchParameters()
_MATCH_PARAMETERS.useGenericMatchers = True
_MATCH_PARAMETERS.useChirality = True
_MATCH_PARAMETERS.uniquify = False

_ELEMENT_SYMBOL = re.compile("[BCNOFPSKVYIWU]|[A-Z][a-z]|[bcnops]|as|se|te|si")

_SUBSTITUENTS = (
    ("C", Chem.BondType.SINGLE),
    ("O", Chem.BondType.SINGLE),
    ("C(C)=O", Chem.BondType.SINGLE),
    ("O", Chem.BondType.DOUBLE),
)


def parse_class_pattern(pattern: str) -> tuple[Mol | None, Mol | None]:
    """Parse a class pattern into ``(target_mol, query_mol)`` RDKit molecules.

    For the target representation, tries SMILES/CXSMILES parsing first (with
    generic query properties enabled) so explicit valence and aromaticity are
    preserved, falling back to SMARTS parsing. The query representation uses
    :func:`convert_smarts_to_mol`.

    Parameters
    ----------
    pattern : str
        SMILES, CXSMILES, SMARTS, or CXSMARTS string defining a chemical class.

    Returns
    -------
    tuple[Mol | None, Mol | None]
        Pair of ``(target_mol, query_mol)``; either element may be ``None`` if
        parsing fails.
    """
    target_mol = convert_smiles_to_mol(pattern)
    if target_mol is not None:
        Chem.SetGenericQueriesFromProperties(target_mol)
    else:
        target_mol = convert_smarts_to_mol(pattern)
    query_mol = convert_smarts_to_mol(pattern)
    return target_mol, query_mol


_parse_cached = lru_cache(maxsize=None)(parse_class_pattern)


@cache
def _query_variants(pattern: str) -> list[Mol]:
    """Return the query molecules a class pattern stands for."""
    _, query_mol = _parse_cached(pattern)
    return [] if query_mol is None else enumerate_structures(query_mol)


def _substitute(mol: Mol, substituent: Mol, bond_type: Chem.BondType) -> Mol:
    """Replace the implicit hydrogens of ``mol``, which a pattern leaves open."""
    edited = Chem.RWMol(mol)
    for atom in mol.GetAtoms():
        n_open = atom.GetNumImplicitHs()
        if bond_type == Chem.BondType.DOUBLE:
            n_open = int(atom.GetSymbol() == "C" and n_open >= 2)
        for _ in range(n_open):
            start = edited.GetNumAtoms()
            edited.InsertMol(substituent)
            edited.AddBond(atom.GetIdx(), start, bond_type)
    Chem.SanitizeMol(edited)
    return edited.GetMol()


@cache
def _member_examples(pattern: str) -> list[Mol]:
    """Return plain and substituted members of the class defined by a SMILES-like pattern."""
    mol, query_mol = _parse_cached(pattern)
    members = [
        _substitute(mol, Chem.MolFromSmiles(substituent), bond_type)
        for substituent, bond_type in _SUBSTITUENTS
    ]
    return [
        mol,
        *(m for m in members if m.HasSubstructMatch(query_mol, _MATCH_PARAMETERS)),
    ]


def _atom_alternatives(smarts: str) -> list[set[str]]:
    """Split an atom SMARTS into alternatives, each a set of required conditions."""
    body = smarts.strip("[]")
    if "$" in body or (";" in body and "," in body):
        return [{body}]
    alternatives = [set(re.split("[;&]", part)) for part in body.split(",")]
    for conditions in alternatives:
        for symbol in filter(_ELEMENT_SYMBOL.fullmatch, list(conditions)):
            conditions.add(f"#{Atom(symbol.capitalize()).GetAtomicNum()}")
    return alternatives


def _implies_atom(specific: Atom, general: Atom) -> bool:
    """Return True if every atom matching ``specific`` matches ``general``."""
    allowed = _atom_alternatives(general.GetSmarts())
    return all(
        any(required <= known | {"*"} for required in allowed)
        for known in _atom_alternatives(specific.GetSmarts())
    )


def _implies_bond(specific: Bond, general: Bond) -> bool:
    """Return True if every bond matching ``specific`` matches ``general``."""
    known, allowed = (
        set((bond.GetSmarts() or "-,:").split(",")) for bond in (specific, general)
    )
    return "~" in allowed or known <= allowed


def _implies_query(specific: Mol, general: Mol) -> bool:
    """Return True if some mapping makes ``specific`` imply all of ``general``."""
    return any(
        all(
            _implies_atom(specific.GetAtomWithIdx(idx), atom)
            for idx, atom in zip(mapping, general.GetAtoms(), strict=True)
        )
        and all(
            _implies_bond(
                specific.GetBondBetweenAtoms(
                    mapping[bond.GetBeginAtomIdx()],
                    mapping[bond.GetEndAtomIdx()],
                ),
                bond,
            )
            for bond in general.GetBonds()
        )
        for mapping in specific.GetSubstructMatches(general, _MATCH_PARAMETERS)
    )


def _covered_size(sub_pattern: str, sup_pattern: str) -> int | None:
    """Return the size of ``sup_pattern`` if it covers ``sub_pattern``, else None.

    Patterns that are also SMILES are tested through example members in which the
    positions the pattern leaves open carry hydrogens or other substituents. Other
    SMARTS are compared query by query.
    """
    if "[#" in sub_pattern or convert_smiles_to_mol(sub_pattern) is None:
        _, sub_query = _parse_cached(sub_pattern)

        def _is_covered(query: Mol) -> bool:
            return _implies_query(sub_query, query)

    else:

        def _is_covered(query: Mol) -> bool:
            return all(
                member.HasSubstructMatch(query, _MATCH_PARAMETERS)
                for member in _member_examples(sub_pattern)
            )

    sizes = [
        query.GetNumAtoms() + query.GetNumBonds()
        for query in _query_variants(sup_pattern)
        if _is_covered(query)
    ]
    return max(sizes, default=None)


def _collect_ancestors(
    node: str,
    parents_map: Mapping[str, set[str]],
) -> set[str]:
    """Collect all strict ancestor IDs of ``node`` using cycle-safe BFS."""
    visited: set[str] = set()
    queue: deque[str] = deque(parents_map.get(node, ()))
    while queue:
        parent = queue.popleft()
        if parent == node or parent in visited:
            continue
        visited.add(parent)
        queue.extend(parents_map.get(parent, ()))
    return visited


def _load_existing_parents(taxonomy_file: str | Path) -> dict[str, set[str]]:
    """Load existing ``class -> {parent, ...}`` edges from a taxonomy TSV/CSV."""
    from smartclass.resources.wikidata.transforms._mass import strip_wikidata_prefix

    path = Path(taxonomy_file)
    df = (
        load_tsv_from_path(path)
        if path.suffix.lower() == ".tsv"
        else load_csv_from_path(path)
    )
    parents: dict[str, set[str]] = {}
    for row in df.select(["class", "parent"]).iter_rows():
        child_raw, parent_raw = row[0], row[1]
        if child_raw is None or parent_raw is None:
            continue
        child_id = strip_wikidata_prefix(str(child_raw).strip())
        parent_id = strip_wikidata_prefix(str(parent_raw).strip())
        if child_id and parent_id and child_id != parent_id:
            parents.setdefault(child_id, set()).add(parent_id)
    return parents


def classify_classes(
    classes: Mapping[str, Sequence[str]],
    *,
    superclasses: Mapping[str, Sequence[str]] | None = None,
    closest_only: bool = True,
    exclude_reciprocal: bool = True,
    existing_parents: Mapping[str, set[str]] | None = None,
    skip_existing: bool = True,
) -> list[dict[str, str | int]]:
    """Infer candidate ``subclass_id -> superclass_id`` (``P279``) links.

    A link requires every pattern of the subclass to be covered by a pattern of the
    superclass. Exclusions in superclass patterns (e.g. ``!$(...)``) are only tested
    against a few substituents, so links remain candidates for curation.

    Parameters
    ----------
    classes : Mapping[str, Sequence[str]]
        Mapping of subclass IDs to SMARTS/SMILES/CXSMILES patterns.
    superclasses : Mapping[str, Sequence[str]] | None
        Optional mapping of candidate superclass IDs to patterns. Defaults to
        ``classes`` when omitted.
    closest_only : bool
        Keep only the highest ``matched_ab`` superclass match(es) per subclass.
    exclude_reciprocal : bool
        Discard mutual matches where ``superclass`` also matches ``subclass``.
    existing_parents : Mapping[str, set[str]] | None
        Existing ``class -> {parent, ...}`` taxonomy edges (bare QIDs or IDs).
    skip_existing : bool
        Skip candidate pairs whose IDs are already linked, directly or through
        intermediate classes and in either direction, in ``existing_parents``.

    Returns
    -------
    list[dict[str, str | int]]
        Candidate links sorted by ``(-matched_ab, subclass_id, superclass_id)``.
    """
    from smartclass.resources.wikidata.transforms._mass import strip_wikidata_prefix

    super_map = superclasses if superclasses is not None else classes
    parents_map = existing_parents or {}

    def _best_pair(
        target_patterns: Sequence[str],
        query_patterns: Sequence[str],
    ) -> tuple[int, int, str, str] | None:
        """Return the largest match if every target pattern is covered by a query."""
        best: tuple[int, int, str, str] | None = None
        for t_pat in target_patterns:
            target_mol, _ = _parse_cached(t_pat)
            if target_mol is None:
                continue
            target_ab = target_mol.GetNumAtoms() + target_mol.GetNumBonds()
            covered = False
            for q_pat in query_patterns:
                matched_ab = _covered_size(t_pat, q_pat)
                if matched_ab is None:
                    continue
                covered = True
                if best is None or matched_ab > best[0]:
                    best = (matched_ab, target_ab, t_pat, q_pat)
            if not covered:
                return None
        return best

    matches: list[dict[str, str | int]] = []
    for sub_id, sub_patterns in classes.items():
        for sup_id, sup_patterns in super_map.items():
            if sub_id == sup_id:
                continue
            forward = _best_pair(sub_patterns, sup_patterns)
            if forward is None:
                continue
            if (
                exclude_reciprocal
                and _best_pair(sup_patterns, sub_patterns) is not None
            ):
                continue
            matched_ab, subclass_ab, sub_pat, sup_pat = forward
            matches.append({
                "subclass_id": sub_id,
                "subclass_pattern": sub_pat,
                "superclass_id": sup_id,
                "superclass_pattern": sup_pat,
                "subclass_ab": subclass_ab,
                "matched_ab": matched_ab,
            })

    if closest_only and matches:
        max_ab_by_sub: dict[str, int] = {}
        for match in matches:
            sub_id = str(match["subclass_id"])
            matched_ab = int(match["matched_ab"])
            if sub_id not in max_ab_by_sub or matched_ab > max_ab_by_sub[sub_id]:
                max_ab_by_sub[sub_id] = matched_ab
        matches = [
            match
            for match in matches
            if int(match["matched_ab"]) == max_ab_by_sub[str(match["subclass_id"])]
        ]

    if skip_existing and parents_map:

        def _is_linked(match: Mapping[str, str | int]) -> bool:
            sub_key = strip_wikidata_prefix(str(match["subclass_id"]))
            sup_key = strip_wikidata_prefix(str(match["superclass_id"]))
            return sup_key in _collect_ancestors(
                sub_key,
                parents_map,
            ) or sub_key in _collect_ancestors(sup_key, parents_map)

        matches = [match for match in matches if not _is_linked(match)]

    matches.sort(
        key=lambda row: (
            -int(row["matched_ab"]),
            str(row["subclass_id"]),
            str(row["superclass_id"]),
        ),
    )
    return matches


def build_subclass_quickstatements(
    matches: Sequence[Mapping[str, str | int]],
    *,
    heuristic_qid: str | None = _DEFAULT_HEURISTIC_SMARTS_QID,
    existing_parents: Mapping[str, set[str]] | None = None,
    include_source_value: bool = True,
) -> list[dict[str, str]]:
    """Build QuickStatements CSV records for inferred ``P279`` subclass links.

    When ``existing_parents`` is provided and an inferred superclass is
    strictly more specific than one or more existing direct parents (those
    parents are already strict ancestors of the inferred superclass), redundant
    ``-P279`` removal statements are emitted alongside the new ``P279`` claim.

    Parameters
    ----------
    matches : Sequence[Mapping[str, str | int]]
        Candidate matches returned by :func:`classify_classes`.
    heuristic_qid : str | None
        Wikidata heuristic QID for ``S887``. Defaults to ``Q126909370``
        (*inferred from SMARTS*). None for CXSMILES patterns, which are cited by
        their ``P10718`` value alone.
    existing_parents : Mapping[str, set[str]] | None
        Existing ``class -> {parent, ...}`` taxonomy edges.
    include_source_value : bool
        Whether to emit the source property key (e.g. ``s8533``) alongside ``S887``.

    Returns
    -------
    list[dict[str, str]]
        QuickStatements CSV row dictionaries.
    """
    from smartclass.resources.wikidata.transforms._mass import (
        build_heuristic_reference,
        strip_wikidata_prefix,
    )

    parents_map = existing_parents or {}
    records: list[dict[str, str]] = []
    for match in matches:
        sub_id = strip_wikidata_prefix(str(match["subclass_id"]))
        sup_id = strip_wikidata_prefix(str(match["superclass_id"]))
        pattern = str(match["subclass_pattern"])
        if heuristic_qid is None:
            ref = {"S10718": f'"{pattern}"'}
        else:
            ref = build_heuristic_reference(
                heuristic_qid,
                pattern,
                include_source_value=include_source_value,
            )
        ancestors = _collect_ancestors(sup_id, parents_map)
        redundant_parents = sorted(parents_map.get(sub_id, set()) & ancestors)
        if redundant_parents:
            first, *rest = redundant_parents
            records.append({
                "qid": sub_id,
                "-P279": first,
                "P279": sup_id,
                **ref,
            })
            records.extend({"qid": sub_id, "-P279": old_parent} for old_parent in rest)
        else:
            records.append({
                "qid": sub_id,
                "P279": sup_id,
                **ref,
            })
    return records


def improve_class_hierarchy(
    classes_file: str | None = None,
    *,
    classes_name_id: str = "class",
    classes_name_smarts: str = "structure",
    taxonomy_file: str | None = None,
    closest_only: bool = True,
    exclude_reciprocal: bool = True,
    skip_existing: bool = True,
    heuristic_qid: str | None = _DEFAULT_HEURISTIC_SMARTS_QID,
    include_source_value: bool = True,
    export: bool = True,
    output_dir: Path | str | None = None,
    output_suffix: str = "",
) -> list[dict[str, str | int]]:
    """Infer improved ``P279`` class-to-superclass links and optionally export them.

    Parameters
    ----------
    classes_file : str | None
        Optional path to external classes file. Loads bundled package classes
        when omitted.
    classes_name_id : str
        Column name for class identifiers in ``classes_file``.
    classes_name_smarts : str
        Column name for SMARTS/SMILES/CXSMILES patterns in ``classes_file``.
    taxonomy_file : str | None
        Optional path to existing taxonomy TSV/CSV (columns ``class``, ``parent``).
    closest_only : bool
        Keep only highest ``matched_ab`` superclass match(es) per subclass.
    exclude_reciprocal : bool
        Exclude mutual matches where superclass also matches subclass.
    skip_existing : bool
        Skip links already present or implied in ``taxonomy_file``.
    heuristic_qid : str | None
        Wikidata heuristic QID for ``S887`` in exported QuickStatements, or None
        for CXSMILES patterns.
    include_source_value : bool
        Include the heuristic source property column (e.g. ``s8533``) in QuickStatements.
    export : bool
        Export matches TSV and QuickStatements CSV when True. Files of an earlier
        run are removed when there are no matches.
    output_dir : Path | str | None
        Output directory; defaults to configured ``output_dir``.
    output_suffix : str
        Optional suffix appended before file extensions.

    Returns
    -------
    list[dict[str, str | int]]
        Inferred subclass-to-superclass match records.
    """
    normalized_suffix = _normalize_output_suffix(output_suffix)
    classes = _load_classes(classes_file, classes_name_id, classes_name_smarts)[0]
    existing_parents = (
        _load_existing_parents(taxonomy_file) if taxonomy_file is not None else {}
    )
    logger.info(
        f"Inferring class hierarchy links across {len(classes)} chemical classes...",
    )
    matches = classify_classes(
        classes,
        closest_only=closest_only,
        exclude_reciprocal=exclude_reciprocal,
        existing_parents=existing_parents,
        skip_existing=skip_existing,
    )
    if export:
        qs_records = build_subclass_quickstatements(
            matches,
            heuristic_qid=heuristic_qid,
            existing_parents=existing_parents,
            include_source_value=include_source_value,
        )
        output_path = (
            Path(output_dir) if output_dir is not None else get_config().output_dir
        )
        export_results(
            output_path / f"class_hierarchy_matches{normalized_suffix}.tsv",
            matches,
        )
        export_results(
            output_path / f"class_hierarchy_quickstatements{normalized_suffix}.csv",
            qs_records,
        )
        logger.info(f"Class hierarchy results exported to {output_path}")

    logger.info(f"Class hierarchy inference complete. Found {len(matches)} links.")
    return matches
