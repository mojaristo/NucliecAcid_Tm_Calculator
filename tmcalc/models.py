"""Labeled boxes for the numbers that move between the engine and the GUI.

Units: temperatures in degrees C, dH and dG in kcal/mol, dS in
cal/(mol*K).
"""

from dataclasses import dataclass

from tmcalc.errors import InvalidConditionsError


@dataclass(frozen=True)
class Conditions:
    """The reaction conditions that the user types into the app."""

    na_mM: float = 50.0       # sodium/potassium, in millimolar
    mg_mM: float = 1.5        # magnesium, in millimolar
    dntp_mM: float = 0.2      # dNTPs, in millimolar
    primer_nM: float = 500.0  # primer, in nanomolar
    template_nM: float = 0.0  # template, in nanomolar (0 means ignore it)

    def __post_init__(self):
        """Runs right after a Conditions box is made and checks the numbers."""
        if self.na_mM <= 0:
            raise InvalidConditionsError("Na+ must be greater than 0 mM.")
        if self.mg_mM < 0:
            raise InvalidConditionsError("Mg2+ cannot be negative.")
        if self.dntp_mM < 0:
            raise InvalidConditionsError("dNTPs cannot be negative.")
        if self.primer_nM <= 0:
            raise InvalidConditionsError(
                "Primer concentration must be greater than 0 nM.")
        if self.template_nM < 0:
            raise InvalidConditionsError("Template cannot be negative.")
        if self.primer_nM - self.template_nM / 2 <= 0:
            raise InvalidConditionsError(
                "Template must be less than twice the primer concentration.")


@dataclass(frozen=True)
class PrimerResult:
    """Everything we calculate for one primer."""

    sequence: str      # the cleaned sequence, 5' to 3'
    length: int        # number of letters
    gc_content: float  # percent G + C
    tm: float          # melting temperature, degrees C
    dH: float          # enthalpy change, kcal/mol
    dS: float          # entropy change, cal/(mol*K)
    dG: float          # free energy change at 37 C, kcal/mol


@dataclass(frozen=True)
class PairResult:
    """Everything we calculate for a forward and reverse primer pair."""

    forward: PrimerResult  # results for the forward primer
    reverse: PrimerResult  # results for the reverse primer
    delta_tm: float        # difference between the two Tm values
    annealing_temp: float  # suggested annealing temperature, degrees C


@dataclass(frozen=True)
class HairpinResult:
    """Everything we calculate for an RNA hairpin."""

    sequence: str  # the cleaned RNA sequence
    tm: float      # melting temperature, degrees C
    dH: float      # enthalpy change, kcal/mol
    dS: float      # entropy change, cal/(mol*K)
    dG: float      # free energy change at 37 C, kcal/mol
