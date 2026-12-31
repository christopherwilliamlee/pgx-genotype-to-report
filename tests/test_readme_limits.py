"""The README must name every allele the caller cannot call because of an indel or a repeat."""
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from pgx.caller import EXCLUDED_GENES, IUPAC, Caller, load_cpic

ROOT = Path(__file__).resolve().parent.parent


def test_alleles_behind_indels_and_repeats_are_listed():
    section = (ROOT / "README.md").read_text(encoding="utf-8")
    section = section.split("## What the caller does not read")[1].split("\n## ")[0]
    rows = {m[1]: m[2] for m in re.finditer(r"^\| (\w+) \| (.+?) \|", section, re.M)}
    for gene, model in Caller(load_cpic(ROOT / "data" / "cpic.json")).models.items():
        if gene in EXCLUDED_GENES or model.reference is None:
            continue
        skipped = {rs for a in model.alleles.values() for rs, base in a.bases.items() if base not in IUPAC}
        lost = {a.name for a in model.alleles.values()
                if not a.is_reference and model.required(a) and set(model.required(a)) <= skipped}
        assert lost == set(re.findall(r"`([^`]+)`", rows.get(gene, ""))), gene
