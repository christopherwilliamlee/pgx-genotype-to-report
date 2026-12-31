"""Turns gene calls into report content, then HTML and PDF."""
from __future__ import annotations

import csv
from collections import Counter, OrderedDict, defaultdict
from datetime import date
from pathlib import Path

from jinja2 import Environment, FileSystemLoader, StrictUndefined

from . import annotations as ann
from . import recommendations as rec
from .caller import Caller
from .sources import Participant

ROOT = Path(__file__).resolve().parent.parent
VERSIONS = ("patient", "clinician")


def load_texts(path: Path = ROOT / "data" / "patient_texts.csv") -> dict[str, dict]:
    """Plain-language card texts, keyed by GENE:Phenotype. Editable without touching the code."""
    with open(path, encoding="utf-8-sig", newline="") as f:
        return {row["key"]: row for row in csv.DictReader(f)}


def _default_text(gene: str, phenotype: str) -> dict:
    return {"title": f"Medicines affected by {gene}",
            "explanation": f"Your result ({phenotype.lower()}) changes how your body handles these medicines.",
            "what_to_do": "If you ever need one of them, show this result to your doctor before you start."}


COPIES = {"Ref/Ref": "no copy of the variant", "Ref/Alt": "one copy", "Alt/Alt": "two copies"}


def variant_rows(calls, genes: set[str] | None = None) -> list[dict]:
    """One row per position where a variant was found, for the table in the report.

    A diplotype says which alleles were called; this says what was read at each position, so that a
    participant with a single copy can see that, rather than only the allele name. Ref and Alt are
    relative to the gene's CPIC reference allele, which is not always *1.
    """
    return [{"gene": c.gene, "rsid": o.rsid, "genotype": o.genotype, "zygosity": o.zygosity,
             "copies": COPIES[o.zygosity], "defining": o.defining, "diplotype": c.diplotype}
            for c in calls if c.status == "called" and (genes is None or c.gene in genes)
            for o in c.variants]


class References:
    """Numbered in the order they appear in the report: CPIC guidelines first, then ClinPGx."""

    def __init__(self) -> None:
        self.entries: OrderedDict[str, dict] = OrderedDict()

    def __call__(self, url: str, label: str, kind: str = "clinpgx") -> int:
        if url not in self.entries:
            self.entries[url] = {"n": len(self.entries) + 1, "url": url, "label": label, "kind": kind}
        return self.entries[url]["n"]

    def all(self, kind: str) -> list[dict]:
        return [e for e in self.entries.values() if e["kind"] == kind]


def _without_drugs(finding: ann.Finding) -> str:
    """The text with the drug names taken out, so that rows that differ only in the drug can merge."""
    text = finding.text.lower()
    for drug in finding.annotation.drugs:
        text = text.replace(drug.lower(), "{drug}")
    return text


def by_gene(found: list[ann.Finding], calls, reference: References) -> list[dict]:
    """ClinPGx findings grouped by gene, as the gene-by-gene section of the report shows them.

    ClinPGx writes one annotation per drug, so the same sentence can appear a dozen times with only
    the drug name changed (SLCO1B1 and the statins). Those are merged into one item that lists every
    drug and carries every reference.
    """
    order = {level: i for i, level in enumerate(ann.LEVELS)}
    genes: OrderedDict[str, list] = OrderedDict()
    merged: dict[tuple, dict] = {}
    for finding in sorted(found, key=lambda f: (f.annotation.gene, order.get(f.annotation.level, 9),
                                                f.annotation.drugs)):
        a = finding.annotation
        drugs = ", ".join(a.drugs)
        number = reference(a.url, f"{a.gene} {a.rsid} — {drugs or 'clinical annotation'}")
        key = (a.gene, a.rsid, a.level, a.category, _without_drugs(finding))
        if key in merged:
            item = merged[key]
            item["drugs"] += ", " + drugs
            item["refs"].append(number)
            item["merged"] = True
            continue
        merged[key] = item = {
            "gene": a.gene, "rsid": a.rsid, "level": a.level, "label": a.label, "category": a.category,
            "pediatric": a.pediatric, "drugs": drugs, "genotype": finding.genotype,
            "clinpgx_genotype": finding.clinpgx_genotype, "how": finding.how, "text": finding.text,
            "refs": [number], "merged": False,
        }
        genes.setdefault(a.gene, []).append(item)
    phenotype = {c.gene: c.phenotype_shown for c in calls if c.status == "called"}
    return [{"gene": gene, "phenotype": phenotype.get(gene, ""), "findings": items}
            for gene, items in genes.items()]


def _cards(matches, calls, texts: dict[str, dict], reference: References) -> list[dict]:
    groups = defaultdict(list)
    for recommendation, altered in matches:
        groups[rec.card_gene(recommendation, [c.gene for c in altered])].append(recommendation)
    called = {c.gene: c for c in calls}
    cards = []
    for gene, items in groups.items():
        call = called[gene]
        strength = max(items, key=lambda r: rec.STRENGTH.get(r.strength, 0)).strength
        unknown = defaultdict(set)  # gene that was not assessed -> medicines whose guidance depends on it
        for r in items:
            for other, value in r.genes:
                if value == rec.NO_RESULT:
                    unknown[other].add(r.drug)
        cards.append({
            "call": call,
            "text": texts.get(f"{gene}:{call.phenotype}") or _default_text(gene, call.phenotype),
            "warning": any(r.is_warning for r in items),
            "strength": strength.lower(),
            "rank": rec.STRENGTH.get(strength, 0),
            "drugs": sorted({r.drug for r in items}),
            "recommendations": sorted(items, key=lambda r: (r.drug, r.population)),
            "unknown": {g: sorted(drugs) for g, drugs in sorted(unknown.items())},
            "guidelines": sorted({(r.guideline, r.url) for r in items if r.url}),
            "refs": [reference(url, f"CPIC — {title}", "guideline")
                     for title, url in sorted({(r.guideline, r.url) for r in items if r.url})],
        })
    return sorted(cards, key=lambda c: (not c["warning"], -c["rank"], c["call"].gene))


def build(participant: Participant, cpic: dict, texts: dict[str, dict], caller: Caller | None = None,
          annotations: list[ann.Annotation] | None = None) -> dict:
    """Everything the template needs. Every gene ends up in exactly one group of the summary."""
    calls = (caller or Caller(cpic)).call_all(participant.genotypes, participant.assay)
    reference = References()
    cards = _cards(rec.matching(cpic, calls), calls, texts, reference)
    in_card = {c["call"].gene for c in cards}
    others = [c for c in calls if c.status == "called" and c.gene not in in_card]
    reported = in_card | {c.gene for c in others if c.actionable or c.indeterminate}
    found, unmatched = ann.findings(annotations or [], participant.genotypes)
    return {
        "participant": participant,
        "cards": cards,
        "altered": [c for c in others if c.actionable and not c.indeterminate],
        "indeterminate": [c for c in others if c.indeterminate],
        # Nothing found, but not everything was looked at: kept apart from the genes read in full
        "partial": [c for c in others if c.partial],
        "unchanged": [c for c in others if not c.actionable and not c.indeterminate and not c.partial],
        "not_assessed": [c for c in calls if c.status != "called"],
        "phase_unknown": [c for c in calls if c.phase_alternatives],
        "equal_readings": [c for c in calls if c.equal_readings],
        # Called, but with altered alleles unread whose summed frequency is below the abstention threshold
        "residual": [c for c in calls if c.status == "called" and c.residual_risk and not c.partial],
        "limitations": [(c.gene, text) for c in calls if c.status == "called" for text in c.limitations],
        "variants": variant_rows(calls, reported),
        "all_variants": variant_rows(calls),
        "calls": sorted(calls, key=lambda c: (c.status != "called", not c.actionable, c.gene)),
        "cpic_exported": cpic["about"]["exported"],
        "by_gene": by_gene(found, calls, reference),
        "unmatched": unmatched,
        "matched_how": dict(sorted(Counter(f.how for f in found).items())),
        "annotations_read": len({f.annotation.rsid for f in found}),
        "references": list(reference.entries.values()),
        "guideline_refs": reference.all("guideline"),
        "clinpgx_refs": reference.all("clinpgx"),
    }


def to_html(content: dict, version: str, issued: date | None = None) -> str:
    env = Environment(loader=FileSystemLoader(ROOT / "templates"), autoescape=True, undefined=StrictUndefined,
                      trim_blocks=True, lstrip_blocks=True)
    return env.get_template("report.html.j2").render(**content, version=version,
                                                     issued=(issued or date.today()).isoformat())


FOOTER = """<div style="font:8px Arial,sans-serif;color:#4a5560;width:100%;padding:0 14mm;display:flex;
justify-content:space-between"><span>Demonstration with fictional data. Not for clinical use.</span>
<span><span class="pageNumber"></span> / <span class="totalPages"></span></span></div>"""


def to_pdf(html_files: list[Path]) -> list[Path]:
    from playwright.sync_api import sync_playwright

    written = []
    with sync_playwright() as p:
        browser = p.chromium.launch()
        page = browser.new_page()
        for source in html_files:
            page.goto(source.resolve().as_uri())
            target = source.with_suffix(".pdf")
            page.pdf(path=target, format="Letter", print_background=True, display_header_footer=True,
                     header_template="<span></span>", footer_template=FOOTER,
                     margin={"top": "13mm", "bottom": "16mm", "left": "14mm", "right": "14mm"})
            written.append(target)
        browser.close()
    return written
