"""All genotypes here are synthetic."""
import os
import random
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
from pgx import annotations as ann  # noqa: E402
from pgx import report, sources  # noqa: E402
from pgx.caller import Caller, load_cpic  # noqa: E402

CPIC = load_cpic(ROOT / "data" / "cpic.json")
CALLER = Caller(CPIC)
WORKBOOK = ROOT / "data" / "demo_genotypes.xlsx"
ANNOTATIONS = ann.from_excel()


def content(genotypes, assay="exome"):
    return report.build(sources.Participant("TEST", "Test", assay, genotypes), CPIC, {}, CALLER, ANNOTATIONS)


def finding(result, rsid, drug):
    return next(i for block in result["by_gene"] for i in block["findings"]
                if i["rsid"] == rsid and drug in i["drugs"])


def card(result, gene):
    return next((c for c in result["cards"] if c["call"].gene == gene), None)


def test_demo_participants_get_the_diplotypes_they_were_built_from():
    expected = {
        "DEMO-01": {},
        "DEMO-02": {"CYP2C19": "*2/*2", "SLCO1B1": "*5/*5"},
        "DEMO-03": {"DPYD": "Reference/c.1905+1G>A (*2A)"},
        "DEMO-04": {"TPMT": "*1/*3A", "CYP2C9": "*3/*3"},
        # DEMO-05 was built as *1/*2, but CPIC's reference allele is *38 and *1 differs from it only
        # at rs3758581, where the demo genotypes carry the reference base, so the caller says *38
        "DEMO-05": {"CYP2C19": "*38/*2"},
        "DEMO-06": {"CYP3A5": "*1/*3", "RYR1": "Reference/c.1840C>T", "NAT2": "*5/*5"},
    }
    for p in sources.from_excel(WORKBOOK):
        cards = report.build(p, CPIC, {}, CALLER)["cards"]
        assert {c["call"].gene: c["call"].diplotype for c in cards} == expected[p.code], p.code


def test_an_altered_gene_is_never_listed_as_unchanged():
    for genotypes in ({"rs1800460": ("T", "T"), "rs1142345": ("C", "C")}, {"rs1057910": ("C", "C")},
                      {"rs4244285": ("A", "A")}, {"rs3918290": ("C", "T")}, {"rs2231142": ("T", "T")},
                      {"rs1799930": ("A", "A"), "rs1801280": ("T", "T")}):
        assert not [c.gene for c in content(genotypes)["unchanged"] if c.actionable]


def test_every_gene_appears_once_in_the_summary():
    for p in sources.from_excel(WORKBOOK):
        r = report.build(p, CPIC, {}, CALLER)
        shown = [c["call"].gene for c in r["cards"]] + [
            c.gene for group in ("altered", "indeterminate", "partial", "unchanged", "not_assessed")
            for c in r[group]]
        assert sorted(shown) == sorted(c.gene for c in r["calls"])


def test_missing_partner_gene_uses_the_no_result_guidance():
    tpmt = card(content({"rs1800460": ("T", "T"), "rs1142345": ("C", "C")}), "TPMT")
    assert tpmt["drugs"] == ["azathioprine", "mercaptopurine", "thioguanine"]
    assert "NUDT15" in tpmt["unknown"]
    cyp2c19 = card(content({"rs4244285": ("A", "A")}), "CYP2C19")
    assert "CYP2D6" in cyp2c19["unknown"]


def test_malignant_hyperthermia_is_a_warning():
    mh = card(content({"rs193922747": ("C", "T")}), "RYR1")
    assert mh["warning"] and {"sevoflurane", "succinylcholine"} <= set(mh["drugs"])


def test_only_exomes_warn_about_the_unread_cyp2c19_17_allele():
    reference = {"rs4244285": ("G", "G")}
    assert [g for g, _ in content(reference)["limitations"]] == ["CYP2C19"]
    assert content(reference, "genome")["limitations"] == []
    assert content({**reference, "rs12248560": ("C", "C")})["limitations"] == []


def test_opposite_strand_genotypes_give_the_same_call():
    forward, flipped = ({"rs4244285": pair} for pair in (("G", "A"), ("C", "T")))
    a, b = CALLER.call("CYP2C19", forward), CALLER.call("CYP2C19", flipped)
    assert a.diplotype == b.diplotype and any("opposite strand" in n for n in b.notes)


def test_no_genotypes_means_not_assessed_rather_than_normal():
    r = content({})
    assert not r["cards"] and not r["unchanged"] and len(r["not_assessed"]) == len(r["calls"])


# ---------------------------------------------------------------- partial coverage
# A gene read at a few of its CPIC positions carries almost no evidence that it works
# normally, so "no change found" must not be said about it.

def test_a_gene_read_at_one_position_is_not_reported_as_unchanged():
    """TPMT at 1 of 38 positions leaves 32 altered-function alleles unseen."""
    call = CALLER.call("TPMT", {"rs1142345": ("T", "T")})
    assert call.diplotype == "*1/*1" and call.partial
    r = content({"rs1142345": ("T", "T")})
    assert "TPMT" not in [c.gene for c in r["unchanged"]]
    assert "TPMT" in [c.gene for c in r["partial"]]


def test_a_gene_whose_key_positions_were_all_read_is_reported_as_unchanged():
    """ABCG2 has one position; once it is read, nothing about the gene is unseen."""
    call = CALLER.call("ABCG2", {"rs2231142": ("G", "G")})
    assert not call.partial and not call.unread_alleles
    assert "ABCG2" in [c.gene for c in content({"rs2231142": ("G", "G")})["unchanged"]]


def test_a_gene_with_no_key_position_read_is_not_assessed():
    """rs750424422 defines no altered-function allele, so TPMT was not really tested."""
    call = CALLER.call("TPMT", {"rs750424422": ("C", "C")})
    assert call.status == "not_called" and not call.diplotype
    assert "TPMT" in [c.gene for c in content({"rs750424422": ("C", "C")})["not_assessed"]]


def test_both_reports_name_the_genes_that_were_only_partly_read():
    r = content({"rs1142345": ("T", "T")})
    for version in report.VERSIONS:
        html = report.to_html(r, version)
        assert "only partly read" in html.lower()


def test_the_patient_report_does_not_claim_nothing_was_found_when_coverage_is_partial():
    html = report.to_html(content({"rs1142345": ("T", "T")}), "patient")
    assert "<strong>nothing was found</strong>" not in html


# ---------------------------------------------------------------- unknown phase
# Two variants of the same gene, each heterozygous, may sit on one chromosome or on
# both, and the two readings can have different phenotypes.

def test_a_possible_diplotype_with_a_different_phenotype_is_reported():
    """TPMT *1/*3A and *3B/*3C explain the same genotypes: intermediate or poor.

    CPIC assumes the variants are on one chromosome, so *1/*3A stays the called diplotype and the
    phenotype the recommendation is looked up with; the rarer reading is written alongside it.
    """
    call = CALLER.call("TPMT", {"rs1800460": ("C", "T"), "rs1142345": ("T", "C")})
    assert call.diplotype == "*1/*3A" and call.phenotype == "Intermediate Metabolizer"
    assert call.phase_alternatives == [("*3B/*3C", "Poor Metabolizer")]
    assert call.diplotype_shown == "*1/*3A OR *3B/*3C"
    assert any("genotyping the parents" in note for note in call.notes)


def test_a_call_with_known_phase_is_written_without_an_alternative():
    call = CALLER.call("CYP2C19", {"rs4244285": ("A", "A")})
    assert call.diplotype_shown == call.diplotype == "*2/*2"


def test_a_single_heterozygous_variant_has_no_phase_alternative():
    assert not CALLER.call("TPMT", {"rs1142345": ("T", "C")}).phase_alternatives


def test_both_reports_write_the_two_readings_without_making_them_equals():
    r = content({"rs1800460": ("C", "T"), "rs1142345": ("T", "C")})
    for version in report.VERSIONS:
        html = report.to_html(r, version)
        assert "*1/*3A OR *3B/*3C" in html          # the convention, not two separate results
        assert "poor metabolizer" in html.lower()   # the rarer reading is still named
        assert "genotyping the parents" in html     # and how to settle it
        # The rarer reading is never introduced on its own: the first time it appears in the
        # document, it is inside the pair, after the diplotype CPIC assumes.
        assert html.index("*3B/*3C") == html.index("*1/*3A OR *3B/*3C") + len("*1/*3A OR ")


def test_conflicting_genotypes_are_rejected():
    with pytest.raises(ValueError, match="two different genotypes"):
        sources._build([("A", "exome")], {}, [("A", "rs1", "A", "A"), ("A", "rs1", "A", "G")])


def test_every_report_says_it_is_a_demonstration():
    for p in sources.from_excel(WORKBOOK):
        for version in report.VERSIONS:
            html = report.to_html(report.build(p, CPIC, report.load_texts(), CALLER, ANNOTATIONS), version)
            assert "This participant is fictional. Not for clinical use." in html


def test_each_genotype_gets_the_text_written_for_it():
    """The three genotypes of one annotation must give three different texts, never the same one."""
    rs = "rs3918290"  # DPYD, fluorouracil toxicity
    texts = {pair: finding(content({rs: pair}), rs, "fluorouracil")["text"]
             for pair in (("C", "C"), ("C", "T"), ("T", "T"))}
    assert len(set(texts.values())) == 3
    assert "CC genotype" in texts[("C", "C")] and "CT genotype" in texts[("C", "T")]


def test_a_variant_read_on_the_opposite_strand_still_finds_its_text():
    forward, flipped = content({"rs9923231": ("C", "T")}), content({"rs9923231": ("G", "A")})
    a, b = (finding(r, "rs9923231", "warfarin") for r in (forward, flipped))
    assert a["text"] == b["text"] and b["how"] == "complement" and b["clinpgx_genotype"] == "CT"


def test_annotations_whose_variant_was_not_read_are_left_out():
    result = content({"rs2231142": ("G", "G")})
    assert [block["gene"] for block in result["by_gene"]] == ["ABCG2"]
    assert not content({})["by_gene"]


def test_annotations_that_differ_only_in_the_drug_are_merged():
    item = finding(content({"rs1801159": ("T", "T")}), "rs1801159", "capecitabine")
    assert item["merged"] and item["drugs"] == "capecitabine, fluorouracil" and len(item["refs"]) == 2


def test_references_are_numbered_in_the_order_they_appear():
    result = content({"rs4244285": ("A", "A"), "rs2231142": ("G", "G")})
    numbers = [r["n"] for r in result["references"]]
    assert numbers == list(range(1, len(numbers) + 1))
    assert next(r["kind"] for r in result["references"]) == "guideline"  # CPIC guidelines come first
    shown = [n for block in result["by_gene"] for i in block["findings"] for n in i["refs"]]
    assert shown == sorted(shown)


def test_every_annotation_in_the_workbook_has_a_text_for_each_genotype():
    for a in ANNOTATIONS:
        assert len(a.texts) == 3 and all(a.texts.values()), a.id
        assert a.level in ann.STRONG and a.url.startswith("https://")


def test_the_report_does_not_depend_on_the_order_the_annotations_arrive_in():
    """The workbook and the database hand over the same annotations in a different order.

    References are numbered as they first appear, so without a fixed order the two sources would
    produce different reports from the same data.
    """
    genotypes = {"rs4244285": ("A", "A"), "rs2231142": ("G", "G"), "rs3918290": ("C", "T")}
    shuffled = ANNOTATIONS[:]
    random.Random(0).shuffle(shuffled)
    expected = report.to_html(report.build(sources.Participant("TEST", "Test", "exome", genotypes), CPIC, {}, CALLER, ANNOTATIONS), "clinician")
    assert report.to_html(report.build(sources.Participant("TEST", "Test", "exome", genotypes), CPIC, {}, CALLER, shuffled),
                          "clinician") == expected


@pytest.mark.skipif("TEST_DATABASE_URL" not in os.environ, reason="set TEST_DATABASE_URL to run")
def test_database_and_workbook_give_the_same_reports():
    """What the README promises: the same code, the same output, whichever source it read."""
    people = {p.code: p for p in sources.from_database(os.environ["TEST_DATABASE_URL"])}
    annotations = ann.from_database(os.environ["TEST_DATABASE_URL"])
    texts = report.load_texts()
    for excel in sources.from_excel(WORKBOOK):
        for version in report.VERSIONS:
            from_excel = report.to_html(report.build(excel, CPIC, texts, CALLER, ANNOTATIONS), version)
            from_db = report.to_html(report.build(people[excel.code], CPIC, texts, CALLER, annotations), version)
            assert from_db == from_excel, f"{excel.code} {version}"


@pytest.mark.skipif("TEST_DATABASE_URL" not in os.environ, reason="set TEST_DATABASE_URL to run")
def test_database_and_workbook_give_the_same_participants():
    by_code = lambda people: {p.code: p for p in people}  # noqa: E731
    assert by_code(sources.from_database(os.environ["TEST_DATABASE_URL"])) == by_code(sources.from_excel(WORKBOOK))


@pytest.mark.skipif("TEST_DATABASE_URL" not in os.environ, reason="set TEST_DATABASE_URL to run")
def test_database_and_workbook_give_the_same_annotations():
    by_id = lambda items: {a.id: a for a in items}  # noqa: E731
    assert by_id(ann.from_database(os.environ["TEST_DATABASE_URL"])) == by_id(ANNOTATIONS)


# ---------------------------------------------------------------- unread alleles are weighed by frequency

# Genes with an altered-function allele defined only by an indel or a repeat and a normal reference
# result. CYP3A5 is left out on purpose: its reference *1/*1 is an altered, actionable phenotype
# (tacrolimus), and an actionable result keeps its diplotype.
BLIND_GENES = ["CYP2C9", "DPYD", "NUDT15", "TPMT", "UGT1A1"]
COMMON = ["NUDT15", "UGT1A1"]  # unread alleles add up to 1% or more in some CPIC population group
RARE = ["CYP2C9", "DPYD", "TPMT"]  # they add up to less


def reference_genotypes(gene):
    """Every position the caller can compare, at the CPIC reference base."""
    from pgx.caller import IUPAC
    ref = CALLER.models[gene].reference.bases
    return {rs: (base, base) for rs, base in ref.items() if base in IUPAC and len(IUPAC[base]) == 1}


@pytest.mark.parametrize("gene", COMMON)
def test_a_gene_whose_unread_alleles_are_common_is_never_written_as_normal(gene):
    call = CALLER.call(gene, reference_genotypes(gene), "genome")
    assert call.partial and call.unread_alleles and call.unread_frequency >= 0.01
    assert call.diplotype_shown == "not confirmed"
    assert call.phenotype_shown == "partly read"
    assert "Normal" not in call.phenotype_shown and "*1/*1" not in call.diplotype_shown


@pytest.mark.parametrize("gene", RARE)
def test_a_gene_whose_unread_alleles_are_rare_is_called_and_names_the_risk_that_remains(gene):
    call = CALLER.call(gene, reference_genotypes(gene), "genome")
    assert not call.partial and call.unread_alleles and call.unread_frequency < 0.01
    assert call.phenotype_shown == call.phenotype and call.diplotype_shown == call.diplotype
    assert {name for name, _, _ in call.residual_risk} == set(call.unread_alleles)


def test_tpmt_is_called_with_star_42_named_and_its_missing_frequency_said():
    """CPIC publishes no frequency for TPMT *42, so it adds nothing to the sum; the report must say so."""
    call = CALLER.call("TPMT", reference_genotypes("TPMT"), "genome")
    assert call.diplotype_shown == "*1/*1" and ("*42", None, "") in call.residual_risk
    html = report.to_html(content(reference_genotypes("TPMT"), "genome"), "clinician")
    assert "*42" in html and "no frequency in CPIC" in html


def test_the_frequency_of_the_unread_allele_is_the_highest_group_not_an_average():
    call = CALLER.call("CYP2C9", reference_genotypes("CYP2C9"), "genome")
    by_name = {name: (freq, group) for name, freq, group in call.residual_risk}
    assert by_name["*6"] == (0.00880176, "Sub-Saharan African")
    assert call.unread_group == "Sub-Saharan African" and call.unread_frequency == pytest.approx(0.0088, abs=1e-4)  # *25 is in another group: groups are summed separately


def test_ugt1a1_with_the_repeat_unread_is_not_normal_even_though_every_snv_is_reference():
    call = CALLER.call("UGT1A1", reference_genotypes("UGT1A1"), "genome")
    assert call.diplotype == "*1/*1"  # what the positions read allow: kept for the grouping logic
    assert {"*28", "*36", "*37"} <= set(call.unread_alleles)
    assert call.unread_frequency > 0.3  # *28 alone is 15% to 41% depending on the group


def test_the_threshold_is_the_only_thing_that_separates_the_two_outcomes(monkeypatch):
    from pgx import caller
    monkeypatch.setattr(caller, "ABSTAIN_FREQUENCY", 0.0001)
    assert CALLER.call("TPMT", reference_genotypes("TPMT"), "genome").partial is False  # *42 has no frequency
    assert CALLER.call("CYP2C9", reference_genotypes("CYP2C9"), "genome").partial
    monkeypatch.setattr(caller, "ABSTAIN_FREQUENCY", 0.6)
    assert not CALLER.call("UGT1A1", reference_genotypes("UGT1A1"), "genome").partial


def test_a_gene_without_any_frequency_in_the_table_abstains():
    call = Caller(CPIC, frequencies={}).call("TPMT", reference_genotypes("TPMT"), "genome")
    assert call.partial


def test_a_sparse_input_still_abstains():
    """TPMT read at one position leaves most altered alleles unseen, and together they are common."""
    call = CALLER.call("TPMT", {"rs1142345": ("T", "T")})
    assert call.partial and call.unread_frequency >= 0.01


def test_the_report_tables_say_partly_read_where_they_used_to_say_normal():
    r = content({rs: g for gene in ("UGT1A1", "NUDT15") for rs, g in reference_genotypes(gene).items()}, "genome")
    assert {"UGT1A1", "NUDT15"} <= {c.gene for c in r["partial"]}
    html = report.to_html(r, "clinician")
    for gene in ("UGT1A1", "NUDT15"):
        row = next((line for line in html.splitlines()
                    if f"<td><em>{gene}</em></td><td>not confirmed</td><td>partly read</td>" in line), None)
        assert row, gene
        assert "Normal Metabolizer" not in row and "*1/*1" not in row


def test_an_altered_result_keeps_its_diplotype_even_if_other_alleles_were_not_read():
    call = CALLER.call("TPMT", {**reference_genotypes("TPMT"), "rs1142345": ("T", "C")}, "genome")
    assert call.actionable and not call.partial and call.diplotype_shown == "*1/*3C"


def test_a_partly_read_partner_gene_is_searched_as_no_result_not_as_normal():
    """TPMT altered with NUDT15 only partly read: the CPIC row written for an unknown NUDT15 applies."""
    genotypes = {**reference_genotypes("NUDT15"), **reference_genotypes("TPMT"), "rs1142345": ("T", "C")}
    assert CALLER.call("NUDT15", genotypes, "genome").partial
    tpmt = card(content(genotypes, "genome"), "TPMT")
    assert tpmt and "NUDT15" in tpmt["unknown"]


# ---------------------------------------------------------------- equally likely readings: the most severe first

def nat2_genotypes():
    """Synthetic: 341T>C and 590G>A heterozygous, 803G>A homozygous, everything else reference.

    Unphased, this is `*16/*6` (Poor) or `*30/*4` (Intermediate), at the same cost.
    """
    return {**reference_genotypes("NAT2"), "rs1801280": ("T", "C"), "rs1799930": ("G", "A"), "rs1208": ("A", "A")}


def test_equally_likely_readings_report_the_most_severe_phenotype_first():
    call = CALLER.call("NAT2", nat2_genotypes(), "genome")
    assert (call.diplotype, call.phenotype) == ("*16/*6", "Poor Metabolizer")
    assert call.equal_readings == [("*30/*4", "Intermediate Metabolizer")]
    assert call.diplotype_shown == "*16/*6 OR *30/*4"
    assert any("most severe phenotype is written first" in n for n in call.notes)


def test_the_reported_reading_does_not_depend_on_the_order_the_alleles_arrive_in():
    cpic = load_cpic(report.ROOT / "data" / "cpic.json")
    cpic["definitions"] = list(reversed(cpic["definitions"]))
    call = Caller(cpic).call("NAT2", nat2_genotypes(), "genome")
    assert (call.diplotype, call.phenotype) == ("*16/*6", "Poor Metabolizer")


def test_readings_with_the_same_phenotype_are_not_written_as_alternatives():
    call = CALLER.call("NAT2", {**reference_genotypes("NAT2"), "rs1801280": ("T", "C")}, "genome")
    assert not call.equal_readings and " OR " not in call.diplotype_shown


def test_both_reports_say_the_readings_are_equally_likely():
    r = content(nat2_genotypes(), "genome")
    assert [c.gene for c in r["equal_readings"]] == ["NAT2"]
    for version in report.VERSIONS:
        html = report.to_html(r, version)
        assert "equally likely readings" in html and "*16/*6 OR *30/*4" in html
