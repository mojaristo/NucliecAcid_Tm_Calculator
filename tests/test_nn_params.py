"""Tests for tmcalc/nn_params.py."""
import math

import pytest

from tmcalc import nn_params
from tmcalc.models import Conditions
from tmcalc.sequences import reverse_complement


def test_table_has_all_sixteen_stacks():
    assert len(nn_params.DNA_STACKS) == 16


def test_each_stack_matches_its_reverse_complement():
    for stack in nn_params.DNA_STACKS:
        mirror = reverse_complement(stack)
        assert nn_params.DNA_STACKS[stack] == nn_params.DNA_STACKS[mirror]


def test_known_values_from_the_paper():
    assert nn_params.DNA_STACKS["CG"] == (-10.6, -27.2)
    assert nn_params.DNA_STACKS["AA"] == (-7.9, -22.2)


def test_mirror_stacks_were_filled_in():
    assert nn_params.DNA_STACKS["TT"] == nn_params.DNA_STACKS["AA"]
    assert nn_params.DNA_STACKS["TG"] == nn_params.DNA_STACKS["CA"]


def test_gc_stack_is_more_stable_than_at_rich_stack():
    # a more negative dH means more heat released, so a stronger bond
    assert nn_params.DNA_STACKS["GC"][0] < nn_params.DNA_STACKS["AA"][0]


def test_every_stack_has_negative_dh_and_ds():
    for stack in nn_params.DNA_STACKS:
        dh, ds = nn_params.DNA_STACKS[stack]
        assert dh < 0
        assert ds < 0


def test_initiation_and_symmetry_values():
    assert nn_params.INIT_GC == (0.1, -2.8)
    assert nn_params.INIT_AT == (2.3, 4.1)
    assert nn_params.SYMMETRY_DS == -1.4


# the salt correction


def test_no_magnesium_means_salt_equals_sodium():
    cond = Conditions(na_mM=50, mg_mM=0, dntp_mM=0)
    assert nn_params.effective_salt_mM(cond) == 50


def test_dntps_can_use_up_all_the_magnesium():
    cond = Conditions(na_mM=50, mg_mM=1.0, dntp_mM=2.0)
    assert nn_params.effective_salt_mM(cond) == 50


def test_magnesium_raises_the_effective_salt():
    cond = Conditions(na_mM=50, mg_mM=1.5, dntp_mM=0.2)
    expected = 50 + 120 * math.sqrt(1.3)
    assert nn_params.effective_salt_mM(cond) == pytest.approx(expected)


def test_one_molar_sodium_needs_no_correction():
    cond = Conditions(na_mM=1000, mg_mM=0, dntp_mM=0)
    assert nn_params.salt_entropy_correction(20, cond) == pytest.approx(0.0)


def test_lower_salt_gives_a_negative_correction():
    cond = Conditions(na_mM=50, mg_mM=0, dntp_mM=0)
    assert nn_params.salt_entropy_correction(20, cond) < 0


def test_longer_primer_gets_a_bigger_correction():
    cond = Conditions(na_mM=50, mg_mM=0, dntp_mM=0)
    short = nn_params.salt_entropy_correction(10, cond)
    long = nn_params.salt_entropy_correction(30, cond)
    assert long < short
