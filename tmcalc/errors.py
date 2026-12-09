"""keeps account of errors and tells the user the error instead of crashing"""


class TmCalcError(ValueError):
    """The parent of every error we raise on purpose."""


class InvalidSequenceError(TmCalcError):
    """The sequence is empty, too short, or has a wrong letter."""


class InvalidConditionsError(TmCalcError):
    """The reaction conditions are impossible (for example negative)."""
