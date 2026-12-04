"""STUB engine (Person A replaces these with real implementations).

The GUI imports from core.api. Keep the signatures and returned dict keys
identical to the contract so nothing in gui/ needs to change.
"""
import math


def duplex_tm(seq, conc_nM=250, na_mM=50, mg_mM=0.0, dntp_mM=0.0, kind="DNA"):
    seq = seq.upper()
    gc_n = sum(seq.count(b) for b in "GC")
    tm = 2 * (len(seq) - gc_n) + 4 * gc_n  # Wallace placeholder
    return {"tm": float(tm), "dH": -150.0, "dS": -400.0, "dG37": -9.0,
            "gc": 100 * gc_n / max(len(seq), 1), "length": len(seq)}


def hairpin_tm(seq, stem_range, na_mM=50, kind="RNA"):
    return {"tm": 65.0, "dH": -40.0, "dS": -118.0, "dG37": -3.4,
            "gc": 50.0, "length": len(seq)}


def melting_curve(dH, dS, conc_nM, t_range=(20, 95), n=100):
    """Dummy sigmoid, fraction bound vs temperature (C)."""
    lo, hi = t_range
    temps = [lo + i * (hi - lo) / (n - 1) for i in range(n)]
    fracs = [1 / (1 + math.exp((t - 60) / 3)) for t in temps]
    return temps, fracs


def primer_pair(fwd, rev, template=None, conc_nM=250, na_mM=50,
                mg_mM=1.5, dntp_mM=0.2):
    f = duplex_tm(fwd, conc_nM, na_mM, mg_mM, dntp_mM)
    r = duplex_tm(rev, conc_nM, na_mM, mg_mM, dntp_mM)
    return {"fwd": f, "rev": r,
            "dTm": abs(f["tm"] - r["tm"]),
            "anneal": min(f["tm"], r["tm"]) - 5,
            "amplicon": None, "warnings": []}
