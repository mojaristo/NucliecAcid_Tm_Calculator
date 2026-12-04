"""Shared validation helpers (either person can own this)."""
import re


def clean_sequence(raw, kind="DNA"):
    """Strip whitespace/digits, uppercase, validate. Raises ValueError."""
    seq = re.sub(r"[\s\d]", "", raw).upper()
    if not seq:
        raise ValueError("Sequence is empty.")
    allowed = set("ACGT" if kind == "DNA" else "ACGU")
    bad = sorted(set(seq) - allowed)
    if bad:
        raise ValueError(f"Invalid characters for {kind}: {', '.join(bad)}")
    return seq
