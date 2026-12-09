"""Tests for tmcalc/sequences.py."""
import pytest

from tmcalc.errors import InvalidSequenceError
from tmcalc.sequences import (
    clean_sequence, complement, gc_content, is_self_complementary,
    reverse_complement)


# ---- clean_sequence ------------------------------------------------------

def test_clean_makes_upper_case_and_removes_spaces():
    assert clean_sequence("atg cgt\n") == "ATGCGT"


def test_clean_removes_5_and_3_labels():
    assert clean_sequence("5'-ATGCGT-3'") == "ATGCGT"


def test_clean_rejects_empty():
    with pytest.raises(InvalidSequenceError):
        clean_sequence("   ")


def test_clean_rejects_a_wrong_letter():
    with pytest.raises(InvalidSequenceError, match="X"):
        clean_sequence("ATGXC")


def test_clean_rejects_u_in_dna():
    with pytest.raises(InvalidSequenceError):
        clean_sequence("AUGC", kind="DNA")


def test_clean_accepts_u_in_rna():
    assert clean_sequence("augc", kind="RNA") == "AUGC"


def test_clean_rejects_t_in_rna():
    with pytest.raises(InvalidSequenceError):
        clean_sequence("ATGC", kind="RNA")


def test_clean_rejects_one_letter():
    with pytest.raises(InvalidSequenceError):
        clean_sequence("A")


# ---- gc_content ----------------------------------------------------------

def test_gc_all_gc():
    assert gc_content("GGCC") == 100.0


def test_gc_no_gc():
    assert gc_content("ATAT") == 0.0


def test_gc_half():
    assert gc_content("ATGC") == 50.0


def test_gc_lower_case_is_fine():
    assert gc_content("gcat") == 50.0


def test_gc_rejects_empty():
    with pytest.raises(InvalidSequenceError):
        gc_content("")


# ---- complement and reverse complement -----------------------------------

def test_dna_complement():
    assert complement("ATGC") == "TACG"


def test_dna_reverse_complement():
    assert reverse_complement("ATGC") == "GCAT"


def test_rna_complement():
    assert complement("AUGC", kind="RNA") == "UACG"


def test_rna_reverse_complement():
    assert reverse_complement("AUGC", kind="RNA") == "GCAU"


# ---- is_self_complementary -----------------------------------------------

def test_self_complementary_example():
    assert is_self_complementary("GAATTC") is True


def test_not_self_complementary_example():
    assert is_self_complementary("ATGC") is False
