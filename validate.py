"""Compare our melting temperatures with Biopython's.

For each primer and each set of conditions it prints our Tm, Biopython's
Tm and the difference, then the largest difference it found.
"""

from Bio.SeqUtils import MeltingTemp as mt

from tmcalc.models import Conditions
from tmcalc.sequences import is_self_complementary
from tmcalc.thermo import ThermoEngine

PRIMERS = [
    "CGTTCCAAAGATGTGGGCATGAGCTTAC",
    "ATGCGTACGTAGCTAGCTAG",
    "GCGCGCATATGCGCATATAT",
    "AGAGTTTGATCATGGCTCAG",
    "TACGGCTACCTTGTTACGACTT",
    "GTGCCAGCAGCCGCGGTAA",
    "ATATATATATATATATATAT",
    "GCGCGCGCGCGCGCGCGCGC",
    "TTGACAATTAATCATCGGCTCGTATAATG",
    "CCGGAATTCGATCGATCG",
    "GAATTCGAATTC",
    "ACGTACGTACGTACGT",
]

# Name -> (Na mM, Mg mM, dNTP mM, primer nM, template nM)
CONDITION_SETS = {
    "Biopython defaults": (50, 0, 0, 25, 25),
    "Typical PCR": (50, 1.5, 0.2, 500, 0),
    "High salt, low primer": (100, 2.0, 0.4, 100, 0),
}


def biopython_tm(seq, na, mg, dntp, primer, template):
    """Ask Biopython for the Tm of one primer."""
    return mt.Tm_NN(seq, Na=na, Mg=mg, dNTPs=dntp,
                    dnac1=primer, dnac2=template,
                    selfcomp=is_self_complementary(seq))


def main():
    """Print the comparison table."""
    biggest = 0.0
    for name in CONDITION_SETS:
        na, mg, dntp, primer, template = CONDITION_SETS[name]
        conditions = Conditions(na_mM=na, mg_mM=mg, dntp_mM=dntp,
                                primer_nM=primer, template_nM=template)
        engine = ThermoEngine(conditions)

        print()
        print(name)
        print(f"{'primer':<32}{'ours':>8}{'biopython':>11}{'diff':>8}")
        for seq in PRIMERS:
            ours = engine.analyze_primer(seq).tm
            theirs = biopython_tm(seq, na, mg, dntp, primer, template)
            diff = ours - theirs
            if abs(diff) > biggest:
                biggest = abs(diff)
            print(f"{seq:<32}{ours:>8.5f}{theirs:>11.2f}{diff:>8.5f}")

    print()
    print(f"Largest difference: {biggest:.5f} C")


if __name__ == "__main__":
    main()
