# Ontology Guidelines for `smartclass`

This document records evidence-backed modeling conventions and open-design
decisions for Wikidata chemical classes used by `smartclass` (referencing GitHub
issues [#1](https://github.com/zamboni-lab/smartclass/issues/1),
[#2](https://github.com/zamboni-lab/smartclass/issues/2), and
[#8](https://github.com/zamboni-lab/smartclass/issues/8)).

## 1. "... derivatives" vs "...-oids" vs Combined Labels (Issue #1)

In Wikidata and chemical nomenclature, both suffixes group related chemical
entities around a parent scaffold or motif, but they encode distinct structural
expectations when defining machine-readable SMARTS (`P8533`) or CXSMILES
(`P10718`) patterns:

  | Pattern                             | Meaning                                                                                                                                                                                                                           | Recommended Wikidata & SMARTS guidance                                                                                                                                                                                                                                                     |
  | ---                                 | ---                                                                                                                                                                                                                               | ---                                                                                                                                                                                                                                                                                        |
  | **X derivatives**                   | Compounds structurally derived from (or retaining the core skeleton of) parent entity **X**, typically via substitution, oxidation/reduction, or conjugation at defined attachment points.                                        | Include `X` itself only if community convention treats the parent as a member; otherwise encode the substituted scaffold (e.g., wildcard or hydrogen-count relaxed attachment sites). Link via `P279` (`subclass of`) to the parent structural class.                                      |
  | **X-oids**                          | Broader, often biosynthetic or structural analogue classes sharing a characteristic skeleton or motif with **X** (e.g., *flavonoids*, *terpenoids*, *alkaloids*, *stilbenoids*), including ring-modified or rearranged analogues. | Encode the minimal conserved core (or multiple `P8533`/`P10718` patterns) without over-constraining peripheral oxidation states; note that not every **X-oid** is a strict substructure derivative of **X**.                                                                               |
  | **Combined ("...oid derivatives")** | Substituted or conjugated subclasses of an already broad **X-oid** class (e.g., *flavonoid glycosides*, *methylated X-oids*).                                                                                                     | Allowed when the modifier adds an explicit structural feature or functional substituent beyond the parent **X-oid**. The narrower class should have a strictly larger query pattern (`matched_ab`) and link via `P279` to the **X-oid** parent (see `improveclasshierarchy` for Issue #4). |

Avoid creating redundant **X-oid derivative** items when the definition adds no
new structural constraint over **X-oid** itself, since reciprocal substructure
matches prevent unambiguous `P279` ordering.

## 2. General Formula (`P1673`) Usage (Issue #2)

A live audit of Wikidata's SPARQL endpoint for property
[`P1673`](https://www.wikidata.org/wiki/Property:P1673) (*general formula*)
returned **62 items** with heterogeneous free-text strings, including:

- Markush / generic R-group notation: `R–O–R′`, `R¹—C(=NR²)(—NR³R⁴)`
- Halide / oxyanion shorthand: `HX`, `XO⁻`
- Polymeric / repeating expressions: `CH₃(CH₂)nOH`
- Non-stoichiometric solid-state ranges: `Ag₅₋ₓTe₃ (x = 0.24-0.36)`
- Explicit formulas overlapping `P274`: `C₆H₄(COOH)₂`, `C₈H₁₈`

**Decision:** Do **not** automatically parse `P1673` into SMARTS/SMILES
classification patterns. Free-text general formulas are ambiguous and cannot be
reliably converted into RDKit query graphs. Instead, `smartclass` bundles
[`smartclass/data/queries/classes_general_formula.rq`](../smartclass/data/queries/classes_general_formula.rq)
so curators can audit existing `P1673` statements alongside `P8533` and `P10718`
patterns and manually add formal structure queries where appropriate.

## 3. Functional Groups and Chemical Groups (Issue #8)

Wikidata separates functional group *roles* from structural *fragments*:

- `Q170409` (*functional group*) carries a WikiProject Chemistry usage note
  recommending role assignment via `P2868` (*subject has role*). Live WDQS
  queries show `0` items with `P31 Q170409`, `0` items with `P2868 Q170409`, and
  `17` direct `P279 Q170409` subclasses (none carrying `P8533` or `P233`).
- Active structural fragment definitions live under:
  - `Q141501897` (*type of chemical group* — 161 items: 98 `P10718`, 20 `P233`,
    7 `P2017`)
  - `Q141501962` (*class of chemical groups* — 116 items: 7 `P10718`, 4 `P233`,
    1 `P2017`)
  - (see also `Q23005640`, *chemical group*)

The combined query across `Q170409`, `Q141501897`, and `Q141501962` (plus
`P279+ Q170409`) returns **105 CXSMILES rows** (e.g., `*O |$_AP1$|`,
`*C(=O)* |$_AP1;;;_AP1$|`, `[*]S(=O)(=O)C(F)(F)F |$_AP1$|`) that parse cleanly
with `convert_smarts_to_mol`.

**Decision:** Keep functional/chemical group queries in dedicated
`functional_groups_*.rq` files rather than merging them into `classes_*.rq` or
the whole-compound `P279` hierarchy:

1. Group fragments carry attachment points (`*`, `[*]`, `$_AP1$`) representing
   *parts of* molecules rather than standalone chemical entity classes.
2. Merging them into `classes_taxonomy.rq` would mix `part-of` / substituent
   concepts with `subclass-of` (`P279`) whole-compound classes.
3. Users can opt in explicitly via
   `smartclass querywikidata --include-functional-groups`.
