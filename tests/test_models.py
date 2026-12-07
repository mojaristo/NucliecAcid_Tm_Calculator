"""Tests for tmcalc/models.py."""
from dataclasses import FrozenInstanceError

import pytest

from tmcalc.errors import InvalidConditionsError, TmCalcError
from tmcalc.models import Conditions, PrimerResult


def test_default_conditions_are_valid():
    cond = Conditions()
    assert cond.na_mM > 0
    assert cond.primer_nM > 0


def test_conditions_keep_the_values_we_give():
    cond = Conditions(na_mM=100, mg_mM=2.0)
    assert cond.na_mM == 100
    assert cond.mg_mM == 2.0


def test_zero_sodium_is_rejected():
    with pytest.raises(InvalidConditionsError):
        Conditions(na_mM=0)


def test_negative_magnesium_is_rejected():
    with pytest.raises(InvalidConditionsError):
        Conditions(mg_mM=-1)


def test_negative_dntp_is_rejected():
    with pytest.raises(InvalidConditionsError):
        Conditions(dntp_mM=-0.1)


def test_zero_primer_is_rejected():
    with pytest.raises(InvalidConditionsError):
        Conditions(primer_nM=0)


def test_negative_template_is_rejected():
    with pytest.raises(InvalidConditionsError):
        Conditions(template_nM=-1)


def test_template_more_than_twice_the_primer_is_rejected():
    with pytest.raises(InvalidConditionsError):
        Conditions(primer_nM=10, template_nM=20)


def test_condition_errors_can_be_caught_as_tmcalc_errors():
    with pytest.raises(TmCalcError):
        Conditions(na_mM=-5)


def test_conditions_cannot_be_changed_after_creation():
    cond = Conditions()
    with pytest.raises(FrozenInstanceError):
        cond.na_mM = 100


def test_primer_result_holds_its_values():
    result = PrimerResult("ATGC", 4, 50.0, 12.3, -25.0, -70.0, -3.3)
    assert result.sequence == "ATGC"
    assert result.length == 4
    assert result.tm == 12.3
