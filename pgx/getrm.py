"""How a cell of the GeT-RM consensus table is read when a call is compared with it.

Source: CDC GeT-RM, "Consolidated PGx-HLA table", version 1-22-25 V4, sheet "Table Info":
https://www.cdc.gov/lab-quality/php/get-rm/reference-materials.html

    "Alleles not confirmed by 2 or more assays are shown in parenthesis "( )"."

    "*1 allele (wild type) designation indicates that no variants were identified. There may be
    variants present in the sample that were not tested using the study assays."

The source says what the parentheses mean. What to do with them is a choice made here: a cell with
parentheses anywhere is left out of the headline count and reported apart, because either the call
itself or an alternative to it rests on a single assay. "*1/(*4)", "(*A/*A)" and "*1/*1 (*22)" are
all treated alike, and no side of the comparison is taken to be right.
"""
from __future__ import annotations

import re
from dataclasses import dataclass

# Genes whose consensus was built with the same data the callers are run on.
# Also checked: the CYP2C8/9/19 re-characterisation (PMID 35134542) sequenced its own genomes and
# used 1000 Genomes only to phase, so its cells stay in. Not checked, for lack of the full text:
# PMID 34020041 (CYP2C9, CYP2C19, VKORC1) and PMID 35931342 (TPMT, NUDT15).
CIRCULAR_GENES = {
    "DPYD": "1000 Genomes WGS counted as one of the sources (PMID 39032822)",
}
# Same problem, but only for the cells that cite one study (numbering of the "Study Refs." sheet)
CIRCULAR_STUDIES = {
    "CYP3A5": {"7": "used 1000 Genomes 30x WGS (PMID 37354993)"},
}

# Text that means the cell does not hold exactly one diplotype
UNRESOLVED = re.compile(r"no consensus|\?|\bor\b|,|;|novel|undefined", re.IGNORECASE)


@dataclass(frozen=True)
class Consensus:
    text: str      # the cell as published
    status: str    # "confirmed", "unconfirmed", "unresolved" or "absent"


def read_cell(cell: object) -> Consensus:
    text = "" if cell is None else " ".join(str(cell).split())
    if not text:
        return Consensus(text, "absent")
    if "(" in text or ")" in text:
        return Consensus(text, "unconfirmed")
    if UNRESOLVED.search(text):
        return Consensus(text, "unresolved")
    return Consensus(text, "confirmed")


def left_out_of_headline(gene: str, cell: object, studies: object = "") -> str | None:
    """Why this cell does not count towards the headline number, or None if it does.

    `studies` is the "References" cell next to the genotype, as published ("2", "2,7", "2.4").
    """
    if gene in CIRCULAR_GENES:
        return CIRCULAR_GENES[gene]
    for study in re.findall(r"\d+", str(studies)):
        if study in CIRCULAR_STUDIES.get(gene, {}):
            return CIRCULAR_STUDIES[gene][study]
    status = read_cell(cell).status
    return None if status == "confirmed" else f"consensus {status}"
