"""Shared helpers for Wikidata P2067 molecular mass transforms."""

from __future__ import annotations

from smartclass.chem.conversion.convert_mol_to_mass import (
    DEFAULT_AVERAGE_DECIMALS,
    DEFAULT_MONOISOTOPIC_DECIMALS,
    format_mass,
)

WIKIDATA_ENTITY_PREFIX = "http://www.wikidata.org/entity/"
DALTON_UNIT_QID = "Q483261"
DALTON_UNIT_QS = "U483261"
MONOISOTOPIC_MASS_QID = "Q3297559"
HEURISTIC_SMILES_QID = "Q113907573"
HEURISTIC_ISOMERIC_SMILES_QID = "Q123282952"
HEURISTIC_INCHI_QID = "Q123137214"
HEURISTIC_INCHIKEY_QID = "Q113993940"
HEURISTIC_SMARTS_QID = "Q126909370"

HEURISTIC_SOURCE_COLUMN_BY_QID: dict[str, str] = {
    HEURISTIC_SMILES_QID: "s233",
    HEURISTIC_ISOMERIC_SMILES_QID: "s2017",
    HEURISTIC_INCHI_QID: "s234",
    HEURISTIC_INCHIKEY_QID: "s235",
    HEURISTIC_SMARTS_QID: "s8533",
}


def build_heuristic_reference(
    heuristic_qid: str,
    source_value: str | None = None,
    *,
    include_source_value: bool = True,
) -> dict[str, str]:
    """Build QuickStatements reference columns for a heuristic inference."""
    ref: dict[str, str] = {"S887": heuristic_qid}
    source_col = HEURISTIC_SOURCE_COLUMN_BY_QID.get(heuristic_qid)
    if include_source_value and source_value and source_col is not None:
        ref[source_col] = f'"{source_value}"'
    return ref


def extract_smiles_input(result: dict) -> tuple[str, str]:
    """Extract SMILES input value and corresponding Wikidata heuristic QID."""
    smiles_iso = result.get("smiles_isomeric")
    if smiles_iso:
        return smiles_iso, HEURISTIC_ISOMERIC_SMILES_QID
    smiles = result.get("smiles")
    if smiles:
        return smiles, HEURISTIC_SMILES_QID
    return result.get("smiles_canonical") or "", HEURISTIC_SMILES_QID


def strip_wikidata_prefix(value: str | None) -> str:
    """Strip the Wikidata entity URI prefix from a value if present."""
    if not value or not isinstance(value, str):
        return ""
    if value.startswith(WIKIDATA_ENTITY_PREFIX):
        return value[len(WIKIDATA_ENTITY_PREFIX) :]
    return value


def count_decimal_places(raw_number: str) -> int:
    """Return the number of fractional digits in a decimal number string."""
    cleaned = raw_number.strip().lstrip("+-")
    if "e" in cleaned.lower():
        mantissa = cleaned.lower().split("e", 1)[0]
    else:
        mantissa = cleaned
    if "." not in mantissa:
        return 0
    return len(mantissa.split(".", 1)[1])


def parse_wikidata_mass(result: dict) -> tuple[str, float, str, str] | None:
    """Parse a Wikidata mass binding into value, unit, and QuickStatements literal.

    Parameters
    ----------
    result : dict
        Query result dictionary containing at least ``"mass"``, and optionally
        ``"unit"``, ``"lower"``, and ``"upper"``.

    Returns
    -------
    tuple[str, float, str, str] | None
        Tuple of ``(raw_amount_without_plus, mass_float, unit_qid, old_qs_literal)``,
        or ``None`` if the mass field is missing or unparsable.
    """
    raw = result.get("mass")
    if not raw or not isinstance(raw, str):
        return None

    parts = raw.split("±", 1)
    raw_num = parts[0].strip()
    raw_err = parts[1].strip() if len(parts) > 1 else ""
    if not raw_num:
        return None

    try:
        mass_wd = float(raw_num)
    except ValueError:
        return None

    unit_qid = strip_wikidata_prefix(result.get("unit")) or DALTON_UNIT_QID
    if unit_qid.startswith("Q") and unit_qid[1:].isdigit():
        unit_qs = f"U{unit_qid[1:]}"
    else:
        unit_qs = DALTON_UNIT_QS

    signed_raw = raw_num if raw_num.startswith(("+", "-")) else f"+{raw_num}"
    lower = result.get("lower")
    upper = result.get("upper")
    if (
        isinstance(lower, str)
        and isinstance(upper, str)
        and lower.strip()
        and upper.strip()
    ):
        old_qs = f"{signed_raw}[{lower.strip()},{upper.strip()}]{unit_qs}"
    elif raw_err:
        old_qs = f"{signed_raw}~{raw_err}{unit_qs}"
    else:
        old_qs = f"{signed_raw}{unit_qs}"

    return raw_num.lstrip("+"), mass_wd, unit_qid, old_qs


def is_valid_average_mass(
    raw_amount: str,
    mass_wd: float,
    avg_mass: float,
    exact_mass: float,
    tol: float,
) -> bool:
    """Return True if an existing Wikidata mass matches the average molecular weight."""
    wd_decimals = count_decimal_places(raw_amount)
    avg_tol = max(tol, 0.5 * (10**-wd_decimals) + 0.01)
    diff_avg = abs(avg_mass - mass_wd)
    diff_exact = abs(exact_mass - mass_wd)
    return diff_avg <= avg_tol and diff_avg < diff_exact


def build_add_mass_record(
    qid: str,
    mass: float | None,
    heuristic_qid: str,
    *,
    exact: bool = True,
    decimals: int | None = None,
    include_qualifier: bool = True,
    source_value: str | None = None,
    include_source_value: bool = True,
) -> dict[str, str] | None:
    """Build a QuickStatements CSV record to add a ``P2067`` mass statement."""
    if not qid or mass is None or mass <= 0:
        return None
    resolved_decimals = (
        decimals
        if decimals is not None
        else (DEFAULT_MONOISOTOPIC_DECIMALS if exact else DEFAULT_AVERAGE_DECIMALS)
    )
    formatted = format_mass(mass, resolved_decimals)
    record: dict[str, str] = {
        "qid": qid,
        "P2067": f"+{formatted}{DALTON_UNIT_QS}",
    }
    if exact and include_qualifier:
        record["qal1013"] = MONOISOTOPIC_MASS_QID
    record.update(
        build_heuristic_reference(
            heuristic_qid,
            source_value,
            include_source_value=include_source_value,
        ),
    )
    return record


def build_replace_mass_record(
    result: dict,
    exact_mass: float | None,
    avg_mass: float | None,
    heuristic_qid: str,
    *,
    tol: float = 0.001,
    exact: bool = True,
    decimals: int | None = None,
    include_qualifier: bool = True,
    protect_average_mass: bool = True,
    fix_overprecision: bool = True,
    source_value: str | None = None,
    include_source_value: bool = True,
) -> dict[str, str] | None:
    """Build a QuickStatements CSV record to fix a wrong or overprecise ``P2067`` mass."""
    parsed = parse_wikidata_mass(result)
    if parsed is None:
        return None
    raw_num, mass_wd, unit_qid, old_qs = parsed

    if unit_qid != DALTON_UNIT_QID:
        return None

    criterion = strip_wikidata_prefix(result.get("criterion"))
    if exact and criterion and criterion != MONOISOTOPIC_MASS_QID:
        return None

    target_mass = exact_mass if exact else avg_mass
    if target_mass is None or target_mass <= 0:
        return None

    qid = strip_wikidata_prefix(result.get("structure"))
    if not qid:
        return None

    resolved_decimals = (
        decimals
        if decimals is not None
        else (DEFAULT_MONOISOTOPIC_DECIMALS if exact else DEFAULT_AVERAGE_DECIMALS)
    )
    formatted_new = format_mass(target_mass, resolved_decimals)

    if (
        exact
        and protect_average_mass
        and not criterion
        and avg_mass is not None
        and exact_mass is not None
        and abs(exact_mass - mass_wd) > tol
        and is_valid_average_mass(raw_num, mass_wd, avg_mass, exact_mass, tol)
    ):
        return None

    is_wrong = abs(target_mass - mass_wd) > tol
    is_overprecise = (
        fix_overprecision
        and count_decimal_places(raw_num) > resolved_decimals
        and formatted_new != raw_num
    )
    if not (is_wrong or is_overprecise):
        return None

    record: dict[str, str] = {
        "qid": qid,
        "-P2067": old_qs,
        "P2067": f"+{formatted_new}{DALTON_UNIT_QS}",
    }
    if exact and include_qualifier:
        record["qal1013"] = MONOISOTOPIC_MASS_QID
    record.update(
        build_heuristic_reference(
            heuristic_qid,
            source_value,
            include_source_value=include_source_value,
        ),
    )
    return record
