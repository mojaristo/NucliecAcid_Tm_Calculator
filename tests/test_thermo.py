"""Tests for tmcalc/thermo.py."""
import pytest

from tmcalc.errors import InvalidSequenceError
from tmcalc.models import Conditions
from tmcalc.thermo import ThermoEngine

# At 1 M sodium the salt correction is zero, so we can check the
# nearest-neighbor sums by hand.
ONE_MOLAR = Conditions(na_mM=1000, mg_mM=0, dntp_mM=0, primer_nM=500)
REFERENCE_SEQ = "CGTTCCAAAGATGTGGGCATGAGCTTAC"


# ---- Part A: the sums ----------------------------------------------------

def test_atgc_sums_by_hand():
    # stacks AT + TG + GC, ends A (A-T end) and C (G-C end)
    dh, ds = ThermoEngine(ONE_MOLAR).duplex_thermo("ATGC")
    assert dh == pytest.approx(-7.2 - 8.5 - 9.8 + 2.3 + 0.1)
    assert ds == pytest.approx(-20.4 - 22.7 - 24.4 + 4.1 - 2.8)


def test_self_complementary_sequence_gets_the_symmetry_term():
    # CGCG: stacks CG + GC + CG, both ends G-C, plus the symmetry term
    dh, ds = ThermoEngine(ONE_MOLAR).duplex_thermo("CGCG")
    assert dh == pytest.approx(-10.6 - 9.8 - 10.6 + 0.1 + 0.1)
    assert ds == pytest.approx(-27.2 - 24.4 - 27.2 - 2.8 - 2.8 - 1.4)


# ---- Parts B and C: Tm and one primer ------------------------------------

def test_matches_the_published_biopython_value():
    # The Biopython documentation gives 60.32 C for this sequence with
    # 50 mM Na+, 25 nM primer and 25 nM template.
    cond = Conditions(na_mM=50, mg_mM=0, dntp_mM=0,
                      primer_nM=25, template_nM=25)
    result = ThermoEngine(cond).analyze_primer(REFERENCE_SEQ)
    assert abs(result.tm - 60.32) < 0.05


def test_result_fields_are_filled_in():
    result = ThermoEngine().analyze_primer(" atgc gcta ")
    assert result.sequence == "ATGCGCTA"
    assert result.length == 8
    assert result.gc_content == 50.0
    assert result.dH < 0
    assert result.dS < 0


def test_dg_is_dh_minus_t_times_ds():
    result = ThermoEngine().analyze_primer(REFERENCE_SEQ)
    expected = result.dH - 310.15 * result.dS / 1000
    assert result.dG == pytest.approx(expected)


def test_longer_primer_melts_higher():
    engine = ThermoEngine()
    short = engine.analyze_primer("ATGCGTACGT")
    long = engine.analyze_primer("ATGCGTACGTATGCGTACGT")
    assert long.tm > short.tm


def test_more_gc_melts_higher():
    engine = ThermoEngine()
    at_rich = engine.analyze_primer("ATATATATATATATATATAT")
    gc_rich = engine.analyze_primer("GCGCGCGCGCGCGCGCGCGC")
    assert gc_rich.tm > at_rich.tm


def test_more_sodium_melts_higher():
    low = ThermoEngine(Conditions(na_mM=20, mg_mM=0, dntp_mM=0))
    high = ThermoEngine(Conditions(na_mM=200, mg_mM=0, dntp_mM=0))
    assert (high.analyze_primer(REFERENCE_SEQ).tm
            > low.analyze_primer(REFERENCE_SEQ).tm)


def test_magnesium_raises_tm():
    none = ThermoEngine(Conditions(mg_mM=0, dntp_mM=0))
    some = ThermoEngine(Conditions(mg_mM=2.0, dntp_mM=0.2))
    assert (some.analyze_primer(REFERENCE_SEQ).tm
            > none.analyze_primer(REFERENCE_SEQ).tm)


def test_more_primer_melts_higher():
    low = ThermoEngine(Conditions(primer_nM=50))
    high = ThermoEngine(Conditions(primer_nM=1000))
    assert (high.analyze_primer(REFERENCE_SEQ).tm
            > low.analyze_primer(REFERENCE_SEQ).tm)


def test_bad_sequence_is_rejected():
    with pytest.raises(InvalidSequenceError):
        ThermoEngine().analyze_primer("ATGXC")


def test_self_complementary_primer_works():
    result = ThermoEngine().analyze_primer("GAATTCGAATTC")
    assert result.tm > 0


# ---- Part D: pairs -------------------------------------------------------

def test_pair_delta_tm_and_annealing_temperature():
    pair = ThermoEngine().analyze_pair("ATGCGTACGTAGCTAGCTAG",
                                       "GCGCGCATATGCGCATATAT")
    assert pair.delta_tm == pytest.approx(
        abs(pair.forward.tm - pair.reverse.tm))
    assert pair.annealing_temp == pytest.approx(
        min(pair.forward.tm, pair.reverse.tm) - 5)


def test_identical_primers_have_zero_delta_tm():
    pair = ThermoEngine().analyze_pair(REFERENCE_SEQ, REFERENCE_SEQ)
    assert pair.delta_tm == 0

# the melting curve


def melted_at(temps, melted, target):
    """Return the fraction melted at the temperature closest to target."""
    best = 0
    for i in range(len(temps)):
        if abs(temps[i] - target) < abs(temps[best] - target):
            best = i
    return melted[best]


def test_curve_lists_have_the_same_length_and_start_where_asked():
    temps, melted = ThermoEngine().melting_curve(
        REFERENCE_SEQ, t_min=40, t_max=90, step=1)
    assert len(temps) == len(melted) == 51
    assert temps[0] == 40
    assert temps[-1] == 90


def test_curve_goes_from_paired_to_melted():
    temps, melted = ThermoEngine().melting_curve(REFERENCE_SEQ)
    assert melted[0] < 0.01
    assert melted[-1] > 0.99


def test_curve_only_goes_up_and_stays_between_0_and_1():
    temps, melted = ThermoEngine().melting_curve(REFERENCE_SEQ)
    for i in range(1, len(melted)):
        assert melted[i] >= melted[i - 1]
    for value in melted:
        assert 0 <= value <= 1


def test_curve_is_half_melted_at_the_tm():
    engine = ThermoEngine()
    tm = engine.analyze_primer(REFERENCE_SEQ).tm
    temps, melted = engine.melting_curve(
        REFERENCE_SEQ, t_min=tm - 1, t_max=tm + 1, step=0.01)
    assert abs(melted_at(temps, melted, tm) - 0.5) < 0.01


def test_curve_is_half_melted_at_the_tm_with_template():
    engine = ThermoEngine(Conditions(primer_nM=25, template_nM=25))
    tm = engine.analyze_primer(REFERENCE_SEQ).tm
    temps, melted = engine.melting_curve(
        REFERENCE_SEQ, t_min=tm - 1, t_max=tm + 1, step=0.01)
    assert abs(melted_at(temps, melted, tm) - 0.5) < 0.01


def test_curve_is_half_melted_at_the_tm_for_a_self_complementary_primer():
    engine = ThermoEngine()
    tm = engine.analyze_primer("GAATTCGAATTC").tm
    temps, melted = engine.melting_curve(
        "GAATTCGAATTC", t_min=tm - 1, t_max=tm + 1, step=0.01)
    assert abs(melted_at(temps, melted, tm) - 0.5) < 0.01


def test_bad_temperature_range_is_rejected():
    engine = ThermoEngine()
    with pytest.raises(ValueError):
        engine.melting_curve(REFERENCE_SEQ, t_min=80, t_max=40)
    with pytest.raises(ValueError):
        engine.melting_curve(REFERENCE_SEQ, step=0)
