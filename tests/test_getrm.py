"""The cells are synthetic; they copy the notations found in the GeT-RM table."""
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from pgx.getrm import left_out_of_headline, read_cell


@pytest.mark.parametrize("cell, status", [
    ("*1/*3A", "confirmed"),
    ("GA", "confirmed"),
    ("*1/(*4)", "unconfirmed"),
    ("(*A/*A)", "unconfirmed"),
    ("*1/*1 (*22)", "unconfirmed"),
    ("*1/*1 (*1/*17)", "unconfirmed"),
    ("(*1 + *1)/(*28 + *60)", "unconfirmed"),
    ("*1/*2 or *2/*2", "unresolved"),
    ("*1A/*1L,*1C/*1F", "unresolved"),
    ("no consensus", "unresolved"),
    (None, "absent"),
    ("  ", "absent"),
])
def test_cell_status(cell, status):
    assert read_cell(cell).status == status


def test_only_confirmed_cells_count_towards_the_headline():
    assert left_out_of_headline("CYP2C19", "*1/*2", "2,4") is None
    assert left_out_of_headline("CYP2C19", "*1/(*17)", "2") == "consensus unconfirmed"


def test_circular_consensus_is_left_out():
    assert "39032822" in left_out_of_headline("DPYD", "*1/*1", "2")
    assert "37354993" in left_out_of_headline("CYP3A5", "*1/*3", "2,7")
    assert left_out_of_headline("CYP3A5", "*1/*3", "2") is None


def test_circularity_can_be_limited_to_some_samples():
    assert "35931342" in left_out_of_headline("TPMT", "*1/*3A", "2,6", "NA12753")
    assert left_out_of_headline("TPMT", "*1/*3C", "2,6", "NA18855") is None
