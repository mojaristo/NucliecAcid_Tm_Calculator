import tkinter as tk
from tkinter import ttk, messagebox

from core.api import primer_pair, melting_curve
from core.sequences import clean_sequence
from gui.base_tab import BaseTab


class PrimerPairTab(BaseTab):
    def build_inputs(self):
        ttk.Label(self.inputs, text="Forward primer (5'→3')").grid(row=0, column=0, columnspan=2, sticky="w")
        self.fwd = tk.StringVar()
        ttk.Entry(self.inputs, textvariable=self.fwd, width=34).grid(row=1, column=0, columnspan=2)
        ttk.Label(self.inputs, text="Reverse primer (5'→3')").grid(row=2, column=0, columnspan=2, sticky="w")
        self.rev = tk.StringVar()
        ttk.Entry(self.inputs, textvariable=self.rev, width=34).grid(row=3, column=0, columnspan=2)
        # Template box is a stretch goal; kept in the layout but not wired.
        ttk.Label(self.inputs, text="Template (optional, not wired yet)").grid(row=4, column=0, columnspan=2, sticky="w")
        self.template = tk.Text(self.inputs, width=34, height=4)
        self.template.grid(row=5, column=0, columnspan=2)
        self.add_conditions(6)

    def build_results(self):
        cols = ("length", "gc", "tm", "dH", "dS", "dG37")
        self.table = ttk.Treeview(self.results, columns=cols, show="tree headings", height=2)
        self.table.heading("#0", text="Primer")
        for c, t in zip(cols, ("Length", "GC%", "Tm (°C)", "ΔH", "ΔS", "ΔG37")):
            self.table.heading(c, text=t)
            self.table.column(c, width=80, anchor="center")
        self.table.pack(fill="x")
        self.summary = tk.StringVar()
        ttk.Label(self.results, textvariable=self.summary).pack(anchor="w")
        self.warn = tk.StringVar()
        ttk.Label(self.results, textvariable=self.warn, foreground="#b45309").pack(anchor="w")

    def on_calculate(self):
        try:
            kind = self.kind.get()
            f = clean_sequence(self.fwd.get(), kind)
            r = clean_sequence(self.rev.get(), kind)
            na, mg = float(self.na.get()), float(self.mg.get())
            dntp, conc = float(self.dntp.get()), float(self.conc.get())
        except ValueError as e:
            messagebox.showerror("Input error", str(e))
            return
        res = primer_pair(f, r, None, conc, na, mg, dntp)
        self.table.delete(*self.table.get_children())
        curves, tms = [], []
        self.last_rows = []
        for name, d in (("Forward", res["fwd"]), ("Reverse", res["rev"])):
            self.table.insert("", "end", text=name, values=(
                d["length"], f"{d['gc']:.0f}", f"{d['tm']:.1f}",
                f"{d['dH']:.1f}", f"{d['dS']:.1f}", f"{d['dG37']:.2f}"))
            t, fr = melting_curve(d["dH"], d["dS"], conc)
            curves.append((name, t, fr))
            self.last_rows.append(self.make_row(
                "Primer Pair", name, f if name == "Forward" else r, d,
                pair_dTm_C=round(res["dTm"], 2), pair_annealing_C=round(res["anneal"], 2)))
            tms.append(d["tm"])
        self.plot.draw_curves(curves, tms)
        self.summary.set(f"ΔTm: {res['dTm']:.1f} °C    Suggested annealing: {res['anneal']:.1f} °C")
        self.warn.set("⚠ " + "; ".join(res["warnings"]) if res["warnings"] else "")

    def on_clear(self):
        self.fwd.set(""); self.rev.set("")
        self.template.delete("1.0", "end")
        self.table.delete(*self.table.get_children())
        self.summary.set(""); self.warn.set("")
        self.plot.clear()
