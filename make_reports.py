#!/usr/bin/env python3
"""Pharmacogenetic reports from genotypes: one PDF for the participant, one for their clinician.

Reads the genotypes and the reference tables (CPIC allele definitions, ClinPGx clinical
annotations), calls the diplotype and phenotype of each pharmacogene, and writes the reports.
"""
import argparse
import os
from pathlib import Path

from pgx import annotations as ann
from pgx import report, sources
from pgx.caller import Caller, load_cpic

EXAMPLES = """examples:
  python make_reports.py                              every demo participant, from the workbooks
  python make_reports.py DEMO-02 DEMO-06              only these participants
  python make_reports.py DEMO-02 --version patient    only the plain-language report
  python make_reports.py --output reports             write somewhere else
  python make_reports.py --html-only                  skip the PDF, which needs Chromium
  python make_reports.py --vcf sample.vcf.gz          genotypes from a VCF with rsIDs in the ID column
  python make_reports.py --database postgresql://user@localhost/pgx_demo
                                                      the same reports, read from PostgreSQL

The demo participants are fictional and every page says so. See README.md for where the data
comes from and how to try your own genotypes."""


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, epilog=EXAMPLES,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("codes", nargs="*", metavar="CODE",
                        help="participant codes to report on (default: all of them)")
    source = parser.add_mutually_exclusive_group()
    source.add_argument("--excel", type=Path, default=report.ROOT / "data" / "demo_genotypes.xlsx",
                        metavar="FILE", help="workbook with the participants and their genotypes "
                                             "(default: data/demo_genotypes.xlsx)")
    source.add_argument("--vcf", type=Path, metavar="FILE",
                        help="single- or multi-sample VCF of a genome, with rsIDs in the ID column")
    source.add_argument("--database", nargs="?", const=os.environ.get("DATABASE_URL", ""), metavar="URL",
                        help="read participants and annotations from PostgreSQL instead of the "
                             "workbooks; without a value, uses the DATABASE_URL environment variable")
    parser.add_argument("--annotations", type=Path, default=report.ROOT / "data" / "clinpgx_annotations.xlsx",
                        metavar="FILE", help="workbook with the ClinPGx clinical annotations "
                                             "(default: data/clinpgx_annotations.xlsx); ignored with --database")
    parser.add_argument("--version", choices=[*report.VERSIONS, "both"], default="both",
                        help="which report to write (default: both)")
    parser.add_argument("--output", type=Path, default=Path("output"), metavar="DIR",
                        help="directory for the reports, created if needed (default: output)")
    parser.add_argument("--html-only", action="store_true",
                        help="write only the HTML and skip the PDF, which needs Chromium")
    args = parser.parse_args()

    if args.database == "":
        parser.error("--database needs a URL or the DATABASE_URL environment variable")
    if args.database:
        participants = sources.from_database(args.database)
        annotations = ann.from_database(args.database)
    else:
        participants = sources.from_vcf(args.vcf) if args.vcf else sources.from_excel(args.excel)
        annotations = ann.from_excel(args.annotations)
    if args.codes:
        unknown = set(args.codes) - {p.code for p in participants}
        if unknown:
            parser.error(f"unknown participant(s): {', '.join(sorted(unknown))}")
        participants = [p for p in participants if p.code in args.codes]

    cpic = load_cpic(report.ROOT / "data" / "cpic.json")
    caller, texts = Caller(cpic), report.load_texts()
    versions = report.VERSIONS if args.version == "both" else [args.version]
    args.output.mkdir(parents=True, exist_ok=True)
    files = []
    for participant in participants:
        content = report.build(participant, cpic, texts, caller, annotations)
        for version in versions:
            path = args.output / f"{participant.code}_{version}.html"
            path.write_text(report.to_html(content, version), encoding="utf-8")
            files.append(path)
        genes = ", ".join(c["call"].gene for c in content["cards"]) or "none"
        items = sum(len(g["findings"]) for g in content["by_gene"])
        print(f"{participant.code}: {len(participant.genotypes)} genotypes, cards: {genes}, "
              f"ClinPGx findings: {items}")
    if not args.html_only:
        files = report.to_pdf(files)
    kind = "HTML files" if args.html_only else "PDF reports"
    print(f"{len(files)} {kind} in {args.output.resolve()}")


if __name__ == "__main__":
    main()
