"""The nearest-neighbor table and the salt correction.

Each stack of two neighboring base pairs has two numbers:
    dH in kcal/mol  (heat released when the stack forms)
    dS in cal/(mol*K)  (change in disorder when the stack forms)

The table values were measured in 1 M NaCl.
Source: SantaLucia J Jr. (1998) PNAS 95:1460-1465, Table 1.
"""

import math

from tmcalc.sequences import reverse_complement

# The 10 unique stacks without repeating it complement
UNIQUE_STACKS = {
    "AA": (-7.9, -22.2),   # same as TT
    "AT": (-7.2, -20.4),
    "TA": (-7.2, -21.3),
    "CA": (-8.5, -22.7),   # same as TG
    "GT": (-8.4, -22.4),   # same as AC
    "CT": (-7.8, -21.0),   # same as AG
    "GA": (-8.2, -22.2),   # same as TC
    "CG": (-10.6, -27.2),
    "GC": (-9.8, -24.4),
    "GG": (-8.0, -19.9),   # same as CC
}

# Building a table with all 16 two-letter stacks.
DNA_STACKS = {}
for stack in UNIQUE_STACKS:
    values = UNIQUE_STACKS[stack]
    DNA_STACKS[stack] = values
    DNA_STACKS[reverse_complement(stack)] = values

# Accounts for the cost of starting a helix.
# It is added once for EACH end of the duplex
INIT_GC = (0.1, -2.8)
INIT_AT = (2.3, 4.1)

# Accounts for sequences that are their own reverse complement.
SYMMETRY_DS = -1.4

# SALT CORRECTION
SALT_SLOPE = 0.368   # from SantaLucia 1998: change in dS per neighbor pair
MG_FACTOR = 120.0    # from von Ahsen 2001: how strongly free Mg2+ counts


def effective_salt_mM(conditions):
    """Returns the salt level (mM) that acts like our Na+ and Mg2+ together.
    """
    free_mg = conditions.mg_mM - conditions.dntp_mM
    if free_mg < 0:
        free_mg = 0
    return conditions.na_mM + MG_FACTOR * math.sqrt(free_mg)


def salt_entropy_correction(length, conditions):
    """Return the amount to add to dS for the real salt level.
    """
    salt_molar = effective_salt_mM(conditions) / 1000
    return SALT_SLOPE * (length - 1) * math.log(salt_molar)
