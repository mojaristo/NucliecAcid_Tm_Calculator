"""CSV export. One row per sequence (primer / duplex / hairpin)."""
import csv

COLUMNS = ["tab", "name", "sequence", "length", "gc_percent", "tm_C",
           "dH_kcal_mol", "dS_cal_mol_K", "dG37_kcal_mol",
           "na_mM", "mg_mM", "dntp_mM", "conc_nM", "kind",
           "pair_dTm_C", "pair_annealing_C"]


def export_csv(rows, path):
    """rows: list of dicts keyed by COLUMNS (missing keys become blank)."""
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=COLUMNS, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
