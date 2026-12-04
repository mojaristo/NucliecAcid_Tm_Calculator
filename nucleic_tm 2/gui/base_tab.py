"""Shared layout: inputs (left), plot (right), results (bottom), buttons."""
import tkinter as tk
from tkinter import ttk, filedialog, messagebox

from gui.io_utils import export_csv

from gui.plots import MeltingPlot


class BaseTab(ttk.Frame):
    def __init__(self, parent):
        super().__init__(parent, padding=8)
        self.last_rows = []  # filled by on_calculate, written by Export CSV
        self.columnconfigure(1, weight=1)
        self.rowconfigure(0, weight=1)

        self.inputs = ttk.LabelFrame(self, text="Inputs", padding=8)
        self.inputs.grid(row=0, column=0, sticky="ns", padx=(0, 8))
        self.plot = MeltingPlot(self)
        self.plot.grid(row=0, column=1, sticky="nsew")
        self.results = ttk.LabelFrame(self, text="Results", padding=8)
        self.results.grid(row=1, column=0, columnspan=2, sticky="ew", pady=8)
        self.buttons = ttk.Frame(self)
        self.buttons.grid(row=2, column=0, columnspan=2, sticky="ew")

        self.build_inputs()
        self.build_results()
        self.build_buttons()

    # --- subclasses override these ---
    def build_inputs(self): ...
    def build_results(self): ...
    def on_calculate(self): ...
    def on_clear(self): ...

    def build_buttons(self):
        ttk.Button(self.buttons, text="Calculate", command=self.on_calculate).pack(side="left")
        ttk.Button(self.buttons, text="Clear", command=self.on_clear).pack(side="left", padx=4)
        ttk.Button(self.buttons, text="Export CSV", command=self.on_export_csv).pack(side="right")
        ttk.Button(self.buttons, text="Save plot (PNG)", command=self.plot.save_png).pack(side="right", padx=4)

    def on_export_csv(self):
        if not self.last_rows:
            messagebox.showinfo("Nothing to export", "Run Calculate first.")
            return
        path = filedialog.asksaveasfilename(defaultextension=".csv",
                                            filetypes=[("CSV", "*.csv")])
        if path:
            export_csv(self.last_rows, path)

    def condition_values(self):
        return {"na_mM": self.na.get(), "mg_mM": self.mg.get(),
                "dntp_mM": self.dntp.get(), "conc_nM": self.conc.get(),
                "kind": self.kind.get()}

    def make_row(self, tab, name, seq, d, **extra):
        row = {"tab": tab, "name": name, "sequence": seq, "length": d["length"],
               "gc_percent": round(d["gc"], 1), "tm_C": round(d["tm"], 2),
               "dH_kcal_mol": round(d["dH"], 2), "dS_cal_mol_K": round(d["dS"], 2),
               "dG37_kcal_mol": round(d["dG37"], 2)}
        row.update(self.condition_values())
        row.update(extra)
        return row

    # helpers
    def add_field(self, label, default, row):
        var = tk.StringVar(value=str(default))
        ttk.Label(self.inputs, text=label).grid(row=row, column=0, sticky="w")
        ttk.Entry(self.inputs, textvariable=var, width=10).grid(row=row, column=1, sticky="w", pady=1)
        return var

    def add_conditions(self, start_row):
        box = ttk.LabelFrame(self.inputs, text="Conditions", padding=6)
        box.grid(row=start_row, column=0, columnspan=2, sticky="ew", pady=6)
        self.na = tk.StringVar(value="50")
        self.mg = tk.StringVar(value="1.5")
        self.dntp = tk.StringVar(value="0.2")
        self.conc = tk.StringVar(value="250")
        self.kind = tk.StringVar(value="DNA")
        for i, (lbl, v) in enumerate([("Na+ (mM)", self.na), ("Mg2+ (mM)", self.mg),
                                      ("dNTPs (mM)", self.dntp), ("Primer (nM)", self.conc)]):
            ttk.Label(box, text=lbl).grid(row=i, column=0, sticky="w")
            ttk.Entry(box, textvariable=v, width=8).grid(row=i, column=1, pady=1)
        ttk.Radiobutton(box, text="DNA", variable=self.kind, value="DNA").grid(row=4, column=0)
        ttk.Radiobutton(box, text="RNA", variable=self.kind, value="RNA").grid(row=4, column=1)
