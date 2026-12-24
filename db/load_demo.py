#!/usr/bin/env python3
"""Creates the tables and loads the demo workbook into PostgreSQL. Safe to run again.

    python db/load_demo.py postgresql://user:password@localhost:5432/pgx_demo
"""
import sys
from pathlib import Path

import psycopg

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
from pgx.annotations import from_excel as annotations_from_excel  # noqa: E402
from pgx.sources import from_excel  # noqa: E402


def main(url: str) -> None:
    participants = from_excel(ROOT / "data" / "demo_genotypes.xlsx")
    annotations = annotations_from_excel(ROOT / "data" / "clinpgx_annotations.xlsx")
    codes = [p.code for p in participants]
    with psycopg.connect(url) as connection, connection.cursor() as cursor:
        cursor.execute((ROOT / "db" / "schema.sql").read_text(encoding="utf-8"))
        # Only the demo participants are replaced; other rows are left alone
        for table in ("pgx_restricted.names", "pgx.genotypes", "pgx.participants"):
            cursor.execute(f"DELETE FROM {table} WHERE code = ANY(%s)", (codes,))
        cursor.executemany("INSERT INTO pgx.participants VALUES (%s, %s)", [(p.code, p.assay) for p in participants])
        cursor.executemany("INSERT INTO pgx_restricted.names VALUES (%s, %s)", [(p.code, p.name) for p in participants])
        with cursor.copy("COPY pgx.genotypes FROM STDIN") as copy:
            for p in participants:
                for rsid, pair in p.genotypes.items():
                    copy.write_row((p.code, rsid, *pair))
        cursor.execute("TRUNCATE clinpgx.annotations CASCADE")
        cursor.executemany(
            "INSERT INTO clinpgx.annotations VALUES (%s, %s, %s, %s, %s, %s, %s, %s, %s)",
            [(a.id, a.gene, a.rsid, a.level, ", ".join(a.drugs), a.category, a.population, a.url, a.updated)
             for a in annotations])
        cursor.executemany("INSERT INTO clinpgx.genotype_texts VALUES (%s, %s, %s)",
                           [(a.id, genotype, text) for a in annotations for genotype, text in a.texts.items()])
    print(f"{len(participants)} participants and {len(annotations)} clinical annotations loaded")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    main(sys.argv[1])
