"""Primer warnings for the GUI (pure Python, no Tkinter, easy to test)."""
import re

MAX_DELTA_TM = 5.0


def primer_warnings(name, result):
    """result: a tmcalc PrimerResult. Returns a list of warning strings."""
    seq, out = result.sequence, []
    if seq[-1] not in "GC":
        out.append(f"{name}: no GC clamp (3' end is {seq[-1]})")
    if not 18 <= result.length <= 30:
        out.append(f"{name}: length {result.length} is outside the usual 18-30 nt")
    if not 40 <= result.gc_content <= 60:
        out.append(f"{name}: GC {result.gc_content:.0f}% is outside 40-60%")
    if re.search(r"(A{4,}|C{4,}|G{4,}|T{4,})", seq):
        out.append(f"{name}: run of 4+ identical bases")
    if result.tm < 40 or result.tm > 80:
        out.append(f"{name}: Tm {result.tm:.1f} °C is outside 40-80 °C (check inputs)")
    return out


def pair_warnings(pair):
    out = primer_warnings("Forward", pair.forward) + primer_warnings("Reverse", pair.reverse)
    if pair.delta_tm > MAX_DELTA_TM:
        out.append(f"ΔTm {pair.delta_tm:.1f} °C is larger than {MAX_DELTA_TM:.0f} °C")
    return out
