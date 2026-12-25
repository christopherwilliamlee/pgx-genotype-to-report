#!/usr/bin/env python3
"""Writes data/clinpgx_annotations.xlsx from data/clinpgx_source.json.

The workbook mirrors the two database tables the real pipeline reads, so the demo can run from a
download while the code that uses it is the same. Run from the repository root:

    python scripts/make_clinpgx_workbook.py
"""
import json
from pathlib import Path

from openpyxl import Workbook
from openpyxl.styles import Alignment, Font

ROOT = Path(__file__).resolve().parent.parent
ABOUT = [
    "Clinical annotations from ClinPGx (www.clinpgx.org), formerly PharmGKB. ClinPGx does not endorse this work.",
    "Licence: Creative Commons Attribution-ShareAlike 4.0 International (http://creativecommons.org/licenses/by-sa/4.0/).",
    "Redistributing this file, or anything derived from it, requires the same licence and this attribution.",
    "Changes made: a subset (levels 1A-2A, the variants the demo participants carry), fields renamed into",
    "two tables, and runs of whitespace collapsed. The annotation texts themselves are unchanged.",
    "ClinPGx data is for research purposes and may not be offered for sale as a commercial item.",
    "annotations: one row per clinical annotation. genotype_texts: one row per genotype of each annotation.",
    "The same two tables exist in PostgreSQL (db/schema.sql); the reports are the same from either source.",
    "See LICENSE-DATA.md in the repository for the full terms.",
]


def main() -> None:
    annotations = json.loads((ROOT / "data" / "clinpgx_source.json").read_text(encoding="utf-8"))
    book = Workbook()
    about = book.active
    about.title = "about"
    for line in ABOUT:
        about.append([line])
    about.column_dimensions["A"].width = 110

    head = book.create_sheet("annotations")
    head.append(["annotation_id", "gene", "rsid", "level", "drugs", "category", "population", "url", "updated"])
    texts = book.create_sheet("genotype_texts")
    texts.append(["annotation_id", "genotype", "text"])
    for a in annotations:
        head.append([a["id"], a["gene"], a["rsid"], a["level"], a["drugs"], a["category"],
                     a["population"] or "", a["url"], a["updated"]])
        for genotype, text in sorted(a["texts"].items()):
            texts.append([a["id"], genotype, text])

    for sheet, widths in ((head, (14, 12, 14, 7, 34, 15, 12, 46, 11)), (texts, (14, 10, 160))):
        for cell, width in zip(sheet[1], widths, strict=True):
            cell.font = Font(bold=True)
            sheet.column_dimensions[cell.column_letter].width = width
        sheet.freeze_panes = "A2"
    for row in texts.iter_rows(min_row=2, min_col=3, max_col=3):
        row[0].alignment = Alignment(wrap_text=False, vertical="top")

    target = ROOT / "data" / "clinpgx_annotations.xlsx"
    book.save(target)
    print(f"{target}: {len(annotations)} annotations, {texts.max_row - 1} genotype texts")


if __name__ == "__main__":
    main()
