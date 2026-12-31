"""CPIC drug recommendations for a set of gene calls."""
from __future__ import annotations

import re
from dataclasses import dataclass

from .caller import GeneCall

NO_RESULT = "No Result"  # what CPIC uses when the genotype of one of the genes is unknown
STRENGTH = {"Strong": 3, "Moderate": 2, "Optional": 1}


@dataclass(frozen=True)
class Recommendation:
    id: int
    drug: str
    guideline: str
    url: str
    genes: tuple[tuple[str, str], ...]  # (gene, phenotype or activity score)
    strength: str
    text: str
    population: str

    @property
    def is_warning(self) -> bool:
        return bool(re.search(r"\bavoid\b|contraindicat", self.text, re.I))


def load(cpic: dict) -> list[Recommendation]:
    return [Recommendation(id_, drug, guideline, url, tuple(sorted((genes or {}).items())), strength or "",
                           text or "", (population or "").strip())
            for id_, drug, guideline, url, genes, strength, text, _implications, population in cpic["recommendations"]]


def normal_values(cpic: dict) -> dict[str, str]:
    """Lookup value of the normal phenotype of each gene (score 2.0 for activity-score genes)."""
    method = {g["gene"]: g["method"] for g in cpic["genes"]}
    normal = {}
    for gene in {row[0] for row in cpic["phenotypes"]}:
        if method.get(gene) == "ACTIVITY_SCORE":
            normal[gene] = "2.0"
        elif gene == "NAT2":  # CPIC has no "Normal" phenotype for NAT2
            normal[gene] = "Rapid Metabolizer"
        else:
            names = [row[1] for row in cpic["phenotypes"] if row[0] == gene and str(row[2]).startswith("Normal")]
            preferred = [n for n in ("Normal Function", "Normal Metabolizer") if n in names]
            if names:
                normal[gene] = (preferred or names)[0]
    return normal


def matching(cpic: dict, calls: list[GeneCall]) -> list[tuple[Recommendation, list[GeneCall]]]:
    """Recommendations that match the participant and differ from those for a normal phenotype.

    A gene that was not assessed matches CPIC's own "No Result" rows, which say what to do when that
    genotype is unknown (TPMT without NUDT15, CYP2C19 without CYP2D6). So does a gene that was only
    partly read: "Normal" is not a result the caller can give for it, and searching the table with
    "Normal" would pick the recommendation written for a person whose gene was read in full.
    """
    called = {c.gene: c for c in calls if c.status == "called" and c.lookup_value and not c.partial}
    normal = normal_values(cpic)
    rows = load(cpic)
    index = {(r.drug, r.population, r.genes): r for r in rows}

    def changes_prescribing(r: Recommendation, altered: set[str]) -> bool:
        if r.strength in ("No Recommendation", "n/a") or r.text in ("", "n/a"):
            return False
        baseline = tuple((g, normal.get(g, v) if g in altered else v) for g, v in r.genes)
        usual = index.get((r.drug, r.population, baseline))
        return usual is None or usual.text.strip() != r.text.strip()

    matches = []
    for r in rows:
        if not r.genes or any(v != (called[g].lookup_value if g in called else NO_RESULT) for g, v in r.genes):
            continue
        altered = [called[g] for g, _ in r.genes if g in called and called[g].actionable]
        if altered and changes_prescribing(r, {c.gene for c in altered}):
            matches.append((r, altered))
    return matches


def card_gene(r: Recommendation, genes: list[str]) -> str:
    """With several altered genes, the drug goes to the one named first in the guideline title."""
    return min(genes, key=lambda g: (r.guideline.find(g) if g in r.guideline else 999, g))


