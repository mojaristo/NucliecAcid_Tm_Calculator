"""CSV export. One row per primer."""
import csv

COLUMNS = ["tab", "name", "sequence", "length", "gc_percent", "tm_C",
           "dH_kcal_mol", "dS_cal_mol_K", "dG37_kcal_mol",
           "na_mM", "mg_mM", "dntp_mM", "primer_nM", "template_nM",
           "pair_dTm_C", "pair_annealing_C"]


def export_csv(rows, path):
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=COLUMNS, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def primer_row(tab, name, r, cond, **extra):
    """r: PrimerResult, cond: Conditions."""
    row = {"tab": tab, "name": name, "sequence": r.sequence, "length": r.length,
           "gc_percent": round(r.gc_content, 1), "tm_C": round(r.tm, 2),
           "dH_kcal_mol": round(r.dH, 2), "dS_cal_mol_K": round(r.dS, 2),
           "dG37_kcal_mol": round(r.dG, 2),
           "na_mM": cond.na_mM, "mg_mM": cond.mg_mM, "dntp_mM": cond.dntp_mM,
           "primer_nM": cond.primer_nM, "template_nM": cond.template_nM}
    row.update(extra)
    return row
