"""The VCF here is synthetic."""
import gzip
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from pgx.sources import from_vcf

HEADER = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSYN-1\tSYN-2\n"


def row(pos, rsid, alt, first, second):
    return f"chr1\t{pos}\t{rsid}\tA\t{alt}\t.\tPASS\t.\tGT:DP\t{first}:30\t{second}:30\n"


def write(tmp_path, body, name="a.vcf"):
    path = tmp_path / name
    opener = gzip.open if name.endswith(".gz") else open
    with opener(path, "wt") as handle:
        handle.write(HEADER + body)
    return path


@pytest.mark.parametrize("name", ["a.vcf", "a.vcf.gz"])
def test_genotypes_are_read_by_rsid_for_each_sample(tmp_path, name):
    body = row(1, "rs1", "G", "0/1", "1|1") + row(2, "rs2;rs3", "G,T", "1/2", "0/0") + row(3, ".", "G", "1/1", "1/1")
    one, two = from_vcf(write(tmp_path, body, name))
    assert (one.code, one.assay) == ("SYN-1", "genome")
    assert one.genotypes == {"rs1": ("A", "G"), "rs2": ("G", "T"), "rs3": ("G", "T")}
    assert two.genotypes == {"rs1": ("G", "G"), "rs2": ("A", "A"), "rs3": ("A", "A")}


@pytest.mark.parametrize("missing", ["./.", ".", "0/.", "1"])
def test_missing_is_never_reference(tmp_path, missing):
    one, _ = from_vcf(write(tmp_path, row(1, "rs1", "G", missing, "0/0")))
    assert one.genotypes == {}


def test_file_without_samples_is_refused(tmp_path):
    path = tmp_path / "a.vcf"
    path.write_text("##fileformat=VCFv4.2\n")
    with pytest.raises(ValueError):
        from_vcf(path)
