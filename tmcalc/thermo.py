"""The melting temperature calculation for DNA primers."""

import math

from tmcalc import nn_params
from tmcalc.models import Conditions, PairResult, PrimerResult
from tmcalc.sequences import clean_sequence, gc_content, is_self_complementary

R = 1.987             # gas constant, cal/(mol*K)
KELVIN = 273.15       # 0 degrees C written in kelvin
BODY_TEMP_K = 310.15  # 37 degrees C written in kelvin
ANNEAL_OFFSET = 5     # annealing temperature is about 5 C below the lower Tm
MAX_LN_K = 60         # keeps exp() from getting absurdly large


class ThermoEngine:
    """Calculates melting temperatures for DNA primers.
    """

    def __init__(self, conditions=None):
        if conditions is None:
            conditions = Conditions()
        self.conditions = conditions

    def duplex_thermo(self, seq):
        """Returns (dH, dS) for a cleaned DNA sequence.

        dH is in kcal/mol and dS is in cal/(mol*K).
        """
        dh = 0.0
        ds = 0.0

        # 1. Adds up every neighbor pair (stack)
        for i in range(len(seq) - 1):
            stack = seq[i:i + 2]
            stack_dh, stack_ds = nn_params.DNA_STACKS[stack]
            dh = dh + stack_dh
            ds = ds + stack_ds

        # 2. Adds the starting cost for each end of the helix
        for end_letter in [seq[0], seq[-1]]:
            if end_letter == "G" or end_letter == "C":
                init_dh, init_ds = nn_params.INIT_GC
            else:
                init_dh, init_ds = nn_params.INIT_AT
            dh = dh + init_dh
            ds = ds + init_ds

        # 3. Sequences that are their own partner get a symmetry term
        if is_self_complementary(seq):
            ds = ds + nn_params.SYMMETRY_DS

        # 4. Correct for the real salt level
        ds = ds + nn_params.salt_entropy_correction(len(seq), self.conditions)

        return dh, ds

    def effective_concentration(self, self_complementary):
        """Returns the strand concentration, in molar, for the Tm equation."""
        primer = self.conditions.primer_nM
        if self_complementary:
            return primer * 1e-9
        template = self.conditions.template_nM
        return (primer - template / 2) * 1e-9

    def melting_temperature(self, dh, ds, self_complementary):
        """Returns the melting temperature in degrees C."""
        conc = self.effective_concentration(self_complementary)
        tm_kelvin = dh * 1000 / (ds + R * math.log(conc))
        return tm_kelvin - KELVIN

    def analyze_primer(self, seq):
        """Analyzes one primer and return a PrimerResult."""
        seq = clean_sequence(seq)
        dh, ds = self.duplex_thermo(seq)
        self_comp = is_self_complementary(seq)
        tm = self.melting_temperature(dh, ds, self_comp)
        dg = dh - BODY_TEMP_K * ds / 1000
        return PrimerResult(seq, len(seq), gc_content(seq), tm, dh, ds, dg)

    def analyze_pair(self, forward, reverse):
        """Analyzes a forward and reverse primer and return a PairResult."""
        fwd = self.analyze_primer(forward)
        rev = self.analyze_primer(reverse)
        delta_tm = abs(fwd.tm - rev.tm)
        lower_tm = min(fwd.tm, rev.tm)
        annealing = lower_tm - ANNEAL_OFFSET
        return PairResult(fwd, rev, delta_tm, annealing)

    # the melting curve

    def melting_curve(self, seq, t_min=None, t_max=None, step=0.5):
        """Return (temperatures, fraction_melted) for one primer.
        """
        result = self.analyze_primer(seq)
        if t_min is None:
            t_min = result.tm - 25
        if t_max is None:
            t_max = result.tm + 25
        if step <= 0 or t_max <= t_min:
            raise ValueError("Need step > 0 and t_max > t_min.")

        self_comp = is_self_complementary(result.sequence)
        conc = self.effective_concentration(self_comp)

        temps = []
        melted = []
        number_of_points = int((t_max - t_min) / step) + 1
        for i in range(number_of_points):
            temp = t_min + i * step
            temp_k = temp + KELVIN

            # Free energy of forming the duplex at this temperature
            dg = result.dH * 1000 - temp_k * result.dS

            # K says how strongly the duplex is favored over single strands
            ln_k = -dg / (R * temp_k)
            if ln_k > MAX_LN_K:
                ln_k = MAX_LN_K
            if ln_k < -MAX_LN_K:
                ln_k = -MAX_LN_K
            k = math.exp(ln_k)

            # Fraction paired, then fraction melted
            paired = k * conc / (1 + k * conc)
            temps.append(temp)
            melted.append(1 - paired)

        return temps, melted
