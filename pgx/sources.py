"""Where participants and genotypes come from: an Excel workbook or a PostgreSQL database.

Both sources return the same Participant objects, so the rest of the code does not know which was used.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path

from .caller import MISSING

ASSAYS = ("exome", "genome")


@dataclass
class Participant:
    code: str
    name: str
    assay: str  # exome | genome
    genotypes: dict[str, tuple[str, str]] = field(default_factory=dict)  # rsID -> two alleles


def _build(people, names: dict[str, str], genotypes) -> list[Participant]:
    participants: dict[str, Participant] = {}
    for code, assay in people:
        if assay not in ASSAYS:
            raise ValueError(f"{code}: assay must be one of {', '.join(ASSAYS)}, not {assay!r}")
        if code in participants:
            raise ValueError(f"{code}: participant listed twice")
        participants[code] = Participant(code, names.get(code) or code, assay)
    for code, rsid, allele1, allele2 in genotypes:
        if code not in participants:
            raise ValueError(f"{code}: genotype for a participant that is not listed")
        if allele1 in MISSING or allele2 in MISSING:
            continue
        pair = (allele1.upper(), allele2.upper())
        previous = participants[code].genotypes.setdefault(rsid, pair)
        if sorted(previous) != sorted(pair):
            raise ValueError(f"{code}: two different genotypes for {rsid}")
    return list(participants.values())


def _rows(sheet, columns: list[str]):
    rows = sheet.iter_rows(values_only=True)
    header = [str(c or "").strip().lower() for c in next(rows)]
    missing = [c for c in columns if c not in header]
    if missing:
        raise ValueError(f"sheet {sheet.title!r}: missing column(s) {', '.join(missing)}")
    index = [header.index(c) for c in columns]
    for row in rows:
        values = tuple("" if row[i] is None else str(row[i]).strip() for i in index)
        if any(values):
            yield values


def from_excel(path: Path) -> list[Participant]:
    from openpyxl import load_workbook

    book = load_workbook(path, read_only=True, data_only=True)
    people = list(_rows(book["participants"], ["code", "name", "assay"]))
    return _build([(code, assay) for code, _, assay in people], {code: name for code, name, _ in people},
                  _rows(book["genotypes"], ["code", "rsid", "allele1", "allele2"]))


def from_database(url: str) -> list[Participant]:
    """Names live in a separate schema so that access to them can be granted separately.

    Without permission to read them, the reports carry only the participant code.
    """
    import psycopg

    with psycopg.connect(url) as connection:
        people = connection.execute("SELECT code, assay FROM pgx.participants ORDER BY code").fetchall()
        genotypes = connection.execute("SELECT code, rsid, allele1, allele2 FROM pgx.genotypes").fetchall()
        try:
            names = dict(connection.execute("SELECT code, name FROM pgx_restricted.names").fetchall())
        except psycopg.errors.InsufficientPrivilege:
            names = {}
    return _build(people, names, genotypes)
