"""ClinPGx clinical annotations: load them, and match each one to the participant's genotype.

An annotation gives one text per genotype of one variant, so the report can say what was found at a
position even when no diplotype-level recommendation applies. Matching is not a string comparison:
the genotype may be read on the opposite strand, written in VCF notation for an indel, or come from
a single X chromosome.
"""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

from .caller import COMPLEMENT

ROOT = Path(__file__).resolve().parent.parent
LEVELS = ("1A", "1B", "2A", "2B", "3", "4")
STRONG = ("1A", "1B", "2A", "2B")
LEVEL_LABEL = {"1A": "Level 1A · strong evidence", "1B": "Level 1B · strong evidence",
               "2A": "Level 2A · moderate evidence", "2B": "Level 2B · moderate evidence",
               "3": "Level 3 · limited evidence", "4": "Level 4 · insufficient evidence"}
CATEGORY_LABEL = {"toxicity": "Toxicity", "efficacy": "Efficacy", "dosage": "Dose",
                  "metabolism/pk": "Metabolism", "pd": "Pharmacodynamics", "other": "Other"}


@dataclass(frozen=True)
class Annotation:
    id: int
    gene: str
    rsid: str
    level: str
    drugs: tuple[str, ...]
    category: str
    population: str
    url: str
    updated: str
    texts: dict[str, str]  # genotype as ClinPGx writes it -> its text

    @property
    def label(self) -> str:
        return LEVEL_LABEL.get(self.level, f"Level {self.level}")

    @property
    def pediatric(self) -> bool:
        return self.population.lower() == "pediatric"


def _split(value: str) -> tuple[str, ...]:
    return tuple(p.strip() for p in (value or "").replace(";", ",").split(",") if p.strip())


def _category(value: str) -> str:
    return ", ".join(CATEGORY_LABEL.get(p.lower(), p) for p in _split(value))


def _build(rows, texts) -> list[Annotation]:
    by_id: dict[int, dict[str, str]] = {}
    for annotation_id, genotype, text in texts:
        if text:
            by_id.setdefault(int(annotation_id), {})[str(genotype).strip()] = " ".join(str(text).split())
    annotations = []
    for annotation_id, gene, rsid, level, drugs, category, population, url, updated in rows:
        annotation_id = int(annotation_id)
        if level not in LEVELS:
            raise ValueError(f"{annotation_id}: unknown evidence level {level!r}")
        annotations.append(Annotation(annotation_id, gene, rsid, level, _split(drugs), _category(category),
                                      population or "", url, str(updated), by_id.get(annotation_id, {})))
    return annotations


def from_excel(path: Path = ROOT / "data" / "clinpgx_annotations.xlsx") -> list[Annotation]:
    from openpyxl import load_workbook

    from .sources import _rows

    book = load_workbook(path, read_only=True, data_only=True)
    return _build(_rows(book["annotations"], ["annotation_id", "gene", "rsid", "level", "drugs", "category",
                                              "population", "url", "updated"]),
                  _rows(book["genotype_texts"], ["annotation_id", "genotype", "text"]))


def from_database(url: str) -> list[Annotation]:
    import psycopg

    with psycopg.connect(url) as connection:
        rows = connection.execute(
            "SELECT annotation_id, gene, rsid, level, drugs, category, population, url, updated"
            " FROM clinpgx.annotations ORDER BY gene, rsid, level, annotation_id").fetchall()
        texts = connection.execute(
            "SELECT annotation_id, genotype, text FROM clinpgx.genotype_texts").fetchall()
    return _build(rows, texts)


def _alleles(genotype: str) -> list[str] | None:
    """The alleles of a genotype as ClinPGx writes it: CT, CTT/del, or a single allele."""
    if "/" in genotype:
        return genotype.split("/")
    if len(genotype) == 2 and set(genotype) <= set("ACGT"):
        return list(genotype)
    if genotype in "ACGT" and genotype:
        return [genotype]
    return None


def match(pair: tuple[str, str], annotation: Annotation) -> tuple[str | None, str]:
    """The genotype of this annotation that the participant carries, and how it was matched.

    how: direct | complement | indel | hemizygous | no match. Flipping the strand is not attempted at
    A/T and C/G variants, where it cannot be told apart from the other homozygote.
    """
    rows = [(genotype, _alleles(genotype)) for genotype in annotation.texts]
    rows = [(genotype, alleles) for genotype, alleles in rows if alleles]
    observed = sorted(pair)

    for genotype, alleles in rows:
        if len(alleles) == 2 and sorted(alleles) == observed:
            return genotype, "direct"
    for genotype, alleles in rows:
        if len(alleles) == 1 and pair[0] == pair[1] == alleles[0]:
            return genotype, "hemizygous"

    universe = {allele for _, alleles in rows for allele in alleles}

    if (all(len(allele) == 1 for allele in observed) and not set(observed) <= universe
            and universe not in ({"A", "T"}, {"C", "G"})):
        flipped = sorted(COMPLEMENT.get(allele, allele) for allele in observed)
        for genotype, alleles in rows:
            if len(alleles) == 2 and sorted(alleles) == flipped:
                return genotype, "complement"

    # deletions in VCF notation (CT/C) against ClinPGx notation (CT/del)
    present = universe - {"del"}
    if "del" in universe and len(present) == 1 and (len(pair[0]) > 1 or len(pair[1]) > 1 or pair[0] != pair[1]):
        longest = max(len(allele) for allele in pair)
        base = next(iter(present))
        mapped = sorted(base if len(allele) == longest and longest > 1 else "del" for allele in pair)
        for genotype, alleles in rows:
            if sorted(alleles) == mapped:
                return genotype, "indel"

    return None, "no match"


@dataclass(frozen=True)
class Finding:
    annotation: Annotation
    genotype: str  # as the participant's genotypes were read
    clinpgx_genotype: str  # as ClinPGx writes it
    how: str
    text: str


def findings(annotations: list[Annotation], genotypes: dict[str, tuple[str, str]],
             levels: tuple[str, ...] = STRONG) -> tuple[list[Finding], list[dict]]:
    """Every annotation whose variant was read, matched to the participant's genotype.

    Returns the matches and the variants that could not be matched, which belong in the quality
    control section rather than silently disappearing.
    """
    found, unmatched = [], []
    # Sorted on the way in, with the key the SQL query uses, so that the report does not depend on
    # the order the annotations arrived in: the references are numbered as they first appear, so an
    # Excel sheet and a database table would otherwise number them differently.
    for annotation in sorted(annotations, key=lambda a: (a.gene, a.rsid, a.level, a.id)):
        pair = genotypes.get(annotation.rsid)
        if pair is None or annotation.level not in levels:
            continue
        read = "".join(sorted(pair)) if len(pair[0]) == len(pair[1]) == 1 else "/".join(pair)
        genotype, how = match(pair, annotation)
        if genotype is None or not annotation.texts.get(genotype):
            unmatched.append({"gene": annotation.gene, "rsid": annotation.rsid,
                              "genotype": read, "level": annotation.level})
            continue
        found.append(Finding(annotation, read, genotype, how, annotation.texts[genotype]))
    return found, unmatched
