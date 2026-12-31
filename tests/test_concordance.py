"""All calls and cells here are synthetic."""
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from pgx.concordance import agrees, compare, compare_with_getrm, from_caller, from_getrm, from_pharmcat
from pgx.nomenclature import LEGACY, NAT2_ALSO, SAME_ERA

AMBIGUOUS = "*1/*3A OR *3B/*3C"


def mine(gene, shown):
    return from_caller(gene, "called", shown)


@pytest.mark.parametrize("gene", ["CACNA1S", "DPYD", "RYR1"])
def test_star_one_is_reference_where_the_reference_has_no_star(gene):
    assert compare(mine(gene, "Reference/Reference"), from_pharmcat(gene, ["*1/*1"])) == "equal"
    assert compare_with_getrm(gene, mine(gene, "Reference/Reference"), from_getrm(gene, "*1/*1")) == "equal"


def test_cftr_reference_has_a_long_name():
    name = "ivacaftor non-responsive CFTR sequence"
    assert compare(mine("CFTR", f"{name}/{name}"), from_pharmcat("CFTR", ["Reference/Reference"])) == "equal"


def test_order_within_a_diplotype_does_not_matter():
    assert compare(mine("CYP2C9", "*1/*2"), from_pharmcat("CYP2C9", ["*2/*1"])) == "equal"


@pytest.mark.parametrize("pharmcat, verdict", [
    (["*1/*3A"], "equal (primary)"),
    (["*1/*3A", "*3B/*3C"], "equal"),
    (["*3B/*3C"], "partial"),
    (["*1/*3C"], "different"),
    (["Unknown/Unknown"], "no call"),
    ([], "no call"),
])
def test_unphased_tpmt_against_pharmcat(pharmcat, verdict):
    assert compare(mine("TPMT", AMBIGUOUS), from_pharmcat("TPMT", pharmcat)) == verdict


def test_unphased_tpmt_against_the_consensus():
    assert compare_with_getrm("TPMT", mine("TPMT", AMBIGUOUS), from_getrm("TPMT", "*1/*3A")) == "equal (primary)"
    assert compare_with_getrm("TPMT", mine("TPMT", AMBIGUOUS), from_getrm("TPMT", "*3B/*3C")) == "partial"


def test_several_pharmcat_diplotypes_do_not_agree_with_a_single_one():
    several = from_pharmcat("TPMT", ["*1/*3A", "*3B/*3C"])
    assert compare_with_getrm("TPMT", several, from_getrm("TPMT", "*1/*3A")) == "partial"
    assert not agrees("partial")


def test_tpmt_suballeles_are_never_merged():
    assert compare_with_getrm("TPMT", mine("TPMT", "*1/*3C"), from_getrm("TPMT", "*1/*3A")) == "different"


def test_gene_not_called():
    assert compare_with_getrm("TPMT", from_caller("TPMT", "not_called", ""), from_getrm("TPMT", "*1/*1")) == "no call"


@pytest.mark.parametrize("gene, shown, cell", [
    ("CYP2C19", "*38/*38", "*1/*1"),
    ("SLCO1B1", "*37/*37", "*1B/*1B"),
    ("UGT1A1", "*1/*80+*28", "*60/*28"),
    ("UGT1A1", "*80/*80", "*60/*60"),
    ("NAT2", "*1/*5", "*5/*12"),
])
def test_published_names_are_equivalent_only_against_the_consensus(gene, shown, cell):
    assert compare_with_getrm(gene, mine(gene, shown), from_getrm(gene, cell)) == "equivalent"


def test_star_38_differs_from_star_1_between_the_two_callers():
    assert compare(mine("CYP2C19", "*38/*38"), from_pharmcat("CYP2C19", ["*1/*1"])) == "different"


def test_nat2_star_4_is_not_the_reference():
    assert compare_with_getrm("NAT2", mine("NAT2", "*1/*1"), from_getrm("NAT2", "*4/*4")) == "different"


@pytest.mark.parametrize("gene, shown, cell", [
    ("NAT2", "*1/*4", "*12/*13"),
    ("SLCO1B1", "*15/*20", "*17/*21"),
    ("NUDT15", "*1/*3", "*1/*2"),
])
def test_legacy_names_are_translated(gene, shown, cell):
    assert compare_with_getrm(gene, mine(gene, shown), from_getrm(gene, cell)) == "equivalent"


@pytest.mark.parametrize("current", NAT2_ALSO["*5"])
def test_a_base_name_does_not_stand_for_its_former_suballeles(current):
    assert compare_with_getrm("NAT2", mine("NAT2", f"*1/{current}"), from_getrm("NAT2", "*1/*5")) == "different"


def test_every_translated_gene_is_marked():
    assert all(not SAME_ERA[gene][0] for gene in LEGACY)


def test_vkorc1_bases_are_on_the_coding_strand():
    call = mine("VKORC1", "rs9923231 reference (C)/rs9923231 variant (T)")
    assert compare_with_getrm("VKORC1", call, from_getrm("VKORC1", "GA")) == "equal"


def test_dpyd_labels_and_star_names():
    stars = {"*9": "c.85T>C"}
    call = mine("DPYD", "Reference/c.85T>C (*9A)")
    assert compare_with_getrm("DPYD", call, from_getrm("DPYD", "*1/*9", stars)) == "equal"


def test_cells_left_out_of_the_headline_are_still_read():
    assert from_getrm("CYP2B6", "*2/(*4)").options == {("*2", "*4")}
    two = from_getrm("CYP2C19", "*1/*1 (*1/*17)")
    assert two.preferred == ("*1", "*1") and len(two.options) == 2
    either = from_getrm("NAT2", "*4/*5 or *5/*6")
    assert either.preferred is None and len(either.options) == 2
    assert from_getrm("UGT1A1", "(*28 + *60)/(*28 + *60)").options == {("*28", "*28")}
    assert not from_getrm("CYP2C19", "no consensus").options


def test_a_partly_read_gene_is_a_no_call_not_a_star_one_star_one():
    from pgx.caller import NOT_CONFIRMED
    call = mine("UGT1A1", NOT_CONFIRMED)
    assert not call.options
    assert compare_with_getrm("UGT1A1", call, from_getrm("UGT1A1", "*60/*60")) == "no call"
    assert compare("UGT1A1" and call, from_pharmcat("UGT1A1", ["*1/*1"])) == "no call"


def test_the_headline_has_three_columns_and_a_no_call_is_not_a_disagreement():
    from pgx.concordance import column
    assert [column(v) for v in ("equal", "equal (primary)", "equivalent")] == ["agree"] * 3
    assert [column(v) for v in ("different", "partial")] == ["disagree"] * 2
    assert column("no call") == "no call"
