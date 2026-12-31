"""What counts as the same call between this caller, PharmCAT and the GeT-RM consensus.

Written before any result of the comparison was produced.

A diplotype is an unordered pair of allele names. Each side gives a set of possible diplotypes and,
when it commits to one, a preferred one. This caller writes `*1/*3A OR *3B/*3C` when phase is
unknown: both are possible and the first is preferred, because it drives the recommendation.
PharmCAT commits only when it returns a single diplotype.

Verdicts, in this order:
    "no call"          one side has no diplotype (a partly read gene counts: it writes none)
    "equal"            both sides give the same set
    "equal (primary)"  one side gives only the preferred diplotype of the other
    "equivalent"       one of the two above, after translating published GeT-RM names (pgx.nomenclature)
    "partial"          the sets share a diplotype that is not enough for any of the above; a
                       consensus of *3B/*3C against `*1/*3A OR *3B/*3C` lands here
    "different"        no diplotype in common

Only "equal", "equal (primary)" and "equivalent" agree.

Amended after the first results, at the author's request: a "no call" is not a disagreement. The
headline reports three counts over the cells that pgx.getrm does not leave out: agree, disagree
("partial" and "different") and no call. Abstaining is a choice the caller makes on purpose, by
allele frequency (pgx.caller.ABSTAIN_FREQUENCY), and counting it as an error would punish the very
cautious behaviour that was asked for. It is not free either: the share of cells that were called is
reported next to the agreement among them, so that a caller cannot look good by calling little.

`Reference` and `*1`: `Reference` means the gene's CPIC reference allele. In the genes whose CPIC
reference is not a star allele (CACNA1S, CFTR, DPYD, RYR1), `*1` means it too, so *1/*1 equals
Reference/Reference. In CYP2C19 the reference is *38, and *38 is not *1.

Every disagreement is attributed in the report to one of these, with the evidence:
    input data   a position that separates the two calls is ./., or the genotype cannot be
                 represented or trusted at that position
    consensus    the study did not test the position, the name is outdated, or one assay only
    this caller  the input has what is needed and this caller does not use it or uses it wrongly
    PharmCAT     the same, for PharmCAT
More than one may apply. "Unexplained" is used when the evidence does not settle it.
"""
from __future__ import annotations

import re
from dataclasses import dataclass

from .getrm import read_cell
from .nomenclature import LEGACY

Diplotype = tuple[str, str]

# Genes whose CPIC reference allele is not a star allele
NAMED_REFERENCE = {
    "CACNA1S": "Reference",
    "CFTR": "ivacaftor non-responsive CFTR sequence",
    "DPYD": "Reference",
    "RYR1": "Reference",
}

# The table gives VKORC1 as bases of c.-1639G>A on the coding strand; CPIC names the + strand
VKORC1_BASES = {"G": "rs9923231 reference (C)", "A": "rs9923231 variant (T)"}


@dataclass(frozen=True)
class Calls:
    options: frozenset[Diplotype]
    preferred: Diplotype | None = None


NO_CALL = Calls(frozenset())


def _pair(a: str, b: str) -> Diplotype:
    return (a, b) if a <= b else (b, a)


def _name(gene: str, allele: str) -> str:
    allele = allele.strip()
    reference = NAMED_REFERENCE.get(gene)
    if reference and allele in ("*1", "Reference"):
        return reference
    if allele == "Reference":
        return "*38" if gene == "CYP2C19" else "*1"
    # DPYD variants are named by their c. notation; the "(*9A)" after it is a label
    return re.sub(r" \(\*\w+\)$", "", allele) if gene == "DPYD" else allele


def diplotype(gene: str, text: str) -> Diplotype | None:
    parts = text.split("/")
    if len(parts) != 2 or any(not p.strip() or "unknown" in p.lower() for p in parts):
        return None
    return _pair(*(_name(gene, p) for p in parts))


def from_caller(gene: str, status: str, shown: str) -> Calls:
    """`shown` is GeneCall.diplotype_shown, what the report writes.

    A partly read gene writes "not confirmed", which is no diplotype, so it is a no call: the
    positions that were read are compatible with `*1/*1`, and that is not the same as `*1/*1`.
    """
    if status != "called":
        return NO_CALL
    pairs = [p for p in (diplotype(gene, t) for t in shown.split(" OR ")) if p]
    return Calls(frozenset(pairs), pairs[0]) if pairs else NO_CALL


def from_pharmcat(gene: str, diplotypes: list[str]) -> Calls:
    pairs = frozenset(p for p in (diplotype(gene, t) for t in diplotypes) if p)
    return Calls(pairs, next(iter(pairs)) if len(pairs) == 1 else None)


def _getrm_diplotype(gene: str, text: str, star_of: dict[str, str]) -> Diplotype | None:
    if gene == "VKORC1":
        bases = text.replace("/", "").strip()
        return _pair(*(VKORC1_BASES[b] for b in bases)) if re.fullmatch("[GA]{2}", bases) else None
    parts = [p.strip() for p in text.split("/")]
    if len(parts) != 2:
        return None
    alleles = []
    for part in parts:
        # "*28 + *60" is one chromosome carrying both; *60 has no CPIC allele
        found = [p.strip() for p in part.split("+") if p.strip() != "*60"] or ["*60"]
        if len(found) != 1 or not re.fullmatch(r"\*\w+|c\.\S+|Reference", found[0]):
            return None
        allele = found[0]
        if gene == "DPYD" and allele != "*1":
            allele = star_of.get(allele, allele)
        alleles.append(_name(gene, allele))
    return _pair(*alleles)


def from_getrm(gene: str, cell: object, dpyd_stars: dict[str, str] | None = None) -> Calls:
    """The consensus cell. `dpyd_stars` maps "*9" to the c. name CPIC uses for that DPYD allele.

    Cells that pgx.getrm keeps out of the headline are still read, to be shown apart: parentheses
    around an allele are dropped; a second diplotype in parentheses, or after "or", is an option.
    """
    text = read_cell(cell).text
    stars = dpyd_stars or {}
    trailing = re.fullmatch(r"(.+?)\s+\(([^()]*/[^()]*)\)", text)
    if trailing:
        texts, committed = [trailing[1], trailing[2]], True
    else:
        texts = re.split(r"\s+or\s+", text.replace("(", "").replace(")", ""))
        committed = len(texts) == 1
    pairs = [p for p in (_getrm_diplotype(gene, t, stars) for t in texts) if p]
    return Calls(frozenset(pairs), pairs[0] if committed else None) if pairs else NO_CALL


def _translated(gene: str, calls: Calls) -> Calls:
    names = LEGACY.get(gene, {})

    def move(pair: Diplotype) -> Diplotype:
        return _pair(*(names.get(a, a) for a in pair))

    return Calls(frozenset(map(move, calls.options)), calls.preferred and move(calls.preferred))


def _strict(a: Calls, b: Calls) -> str:
    if not a.options or not b.options:
        return "no call"
    if a.options == b.options:
        return "equal"
    if (a.preferred and b.options == {a.preferred}) or (b.preferred and a.options == {b.preferred}):
        return "equal (primary)"
    return "partial" if a.options & b.options else "different"


def compare(a: Calls, b: Calls) -> str:
    """Between this caller and PharmCAT, which both use current CPIC names."""
    return _strict(a, b)


def compare_with_getrm(gene: str, a: Calls, consensus: Calls) -> str:
    verdict = _strict(a, consensus)
    if verdict in ("partial", "different") and agrees(_strict(_translated(gene, a), _translated(gene, consensus))):
        return "equivalent"
    return verdict


def agrees(verdict: str) -> bool:
    return verdict in ("equal", "equal (primary)", "equivalent")


def column(verdict: str) -> str:
    """Which of the three headline columns a verdict goes to."""
    if verdict == "no call":
        return "no call"
    return "agree" if agrees(verdict) else "disagree"
