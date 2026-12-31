"""All records and positions here are synthetic."""
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from pgx.gvcf import Position, call, convert, parse, vcf_text

SNV = Position("chr1", 105, "rs1", "A", "G", "GENE")
DEL = Position("chr1", 105, "rs2", "ACGT", "A", "GENE")


def block(start, end, gq=50, min_dp=30, filt="PASS", gt="0/0"):
    return parse(f"chr1\t{start}\t{end}\tC\t<NON_REF>\t{filt}\t{gt}\t{gq}\t40\t{min_dp}")


def variant(pos, ref="A", alt="G", gt="0/1", gq=50, dp=30, filt="PASS"):
    return parse(f"chr1\t{pos}\t.\t{ref}\t{alt},<NON_REF>\t{filt}\t{gt}\t{gq}\t{dp}\t.")


def test_passing_block_is_reference():
    assert call(SNV, [block(100, 110)]).gt == "0/0"


@pytest.mark.parametrize("record, reason", [
    (block(100, 110, gq=19), "GQ"),
    (block(100, 110, min_dp=9), "DP"),
    (block(100, 110, gq=0, min_dp=0), "GQ+DP"),
    (block(100, 110, filt="LowDepth"), "filter"),
    (block(100, 110, gt="./."), "GT"),
])
def test_failing_block_is_missing_not_reference(record, reason):
    result = call(SNV, [record])
    assert (result.gt, result.reason) == ("./.", reason)


def test_thresholds_are_inclusive():
    assert call(SNV, [block(100, 110, gq=20, min_dp=10)]).gt == "0/0"


def test_position_without_record_is_missing():
    assert call(SNV, [block(200, 210)]).reason == "no record"


def test_every_base_of_a_deletion_site_must_pass():
    assert call(DEL, [block(100, 106), block(107, 120)]).gt == "0/0"
    assert call(DEL, [block(100, 106), block(107, 120, gq=5)]).reason == "GQ"
    assert call(DEL, [block(100, 106)]).reason == "no record"


def test_variant_is_copied_without_non_ref():
    result = call(SNV, [variant(105)])
    assert (result.ref, result.alt, result.gt) == ("A", "G", "0/1")
    assert call(SNV, [variant(105, gq=10)]).gt == "./."


def test_variant_starting_elsewhere_makes_the_position_missing():
    assert call(SNV, [variant(103, ref="TTTT", alt="T")]).reason == "overlapping variant"


def test_vcf_has_one_row_per_position_in_order():
    positions = [Position("chr2", 5, "rs3", "C", "T", "GENE"), SNV]
    text = vcf_text("SYNTHETIC", convert(positions, [block(100, 110)]), ["chr1", "chr2"])
    rows = [line.split("\t") for line in text.splitlines() if not line.startswith("#")]
    assert [(r[0], r[1], r[-1]) for r in rows] == [("chr1", "105", "0/0"), ("chr2", "5", "./.")]
