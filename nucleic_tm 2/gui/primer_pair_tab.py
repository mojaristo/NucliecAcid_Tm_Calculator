import tkinter as tk
from tkinter import ttk

from gui.base_tab import BaseTab
from gui.checks import pair_warnings
from gui.io_utils import primer_row


class PrimerPairTab(BaseTab):
    def build_inputs(self):
        ttk.Label(self.inputs, text="Forward primer (5'→3')").grid(row=0, column=0, columnspan=2, sticky="w")
        self.fwd = tk.StringVar()
        ttk.Entry(self.inputs, textvariable=self.fwd, width=34).grid(row=1, column=0, columnspan=2)
        ttk.Label(self.inputs, text="Reverse primer (5'→3')").grid(row=2, column=0, columnspan=2, sticky="w")
        self.rev = tk.StringVar()
        ttk.Entry(self.inputs, textvariable=self.rev, width=34).grid(row=3, column=0, columnspan=2)
        self.add_conditions(4)

    def build_results(self):
        cols = ("length", "gc", "tm", "dH", "dS", "dG")
        self.table = ttk.Treeview(self.results, columns=cols, show="tree headings", height=2)
        self.table.heading("#0", text="Primer")
        self.table.column("#0", width=90)
        heads = ("Length", "GC%", "Tm (°C)", "ΔH (kcal/mol)", "ΔS (cal/mol·K)", "ΔG37 (kcal/mol)")
        for c, t in zip(cols, heads):
            self.table.heading(c, text=t)
            self.table.column(c, width=110, anchor="center")
        self.table.pack(fill="x")
        self.summary = tk.StringVar()
        ttk.Label(self.results, textvariable=self.summary).pack(anchor="w", pady=(4, 0))
        self.warn = tk.StringVar()
        ttk.Label(self.results, textvariable=self.warn, foreground="#b45309",
                  justify="left", wraplength=900).pack(anchor="w")

    def run(self):
        eng = self.engine()
        pair = eng.analyze_pair(self.fwd.get(), self.rev.get())
        self.table.delete(*self.table.get_children())
        self.last_rows = []
        # same temperature range for both curves so they overlay properly
        t_min = min(pair.forward.tm, pair.reverse.tm) - 25
        t_max = max(pair.forward.tm, pair.reverse.tm) + 25
        curves, tms = [], []
        for name, r in (("Forward", pair.forward), ("Reverse", pair.reverse)):
            self.table.insert("", "end", text=name, values=(
                r.length, f"{r.gc_content:.0f}", f"{r.tm:.1f}",
                f"{r.dH:.1f}", f"{r.dS:.1f}", f"{r.dG:.2f}"))
            t, f = eng.melting_curve(r.sequence, t_min, t_max)
            curves.append((name, t, f))
            tms.append(r.tm)
            self.last_rows.append(primer_row(
                "Primer Pair", name, r, eng.conditions,
                pair_dTm_C=round(pair.delta_tm, 2),
                pair_annealing_C=round(pair.annealing_temp, 2)))
        self.plot.draw_curves(curves, tms)
        self.summary.set(f"ΔTm: {pair.delta_tm:.1f} °C      "
                         f"Suggested annealing: {pair.annealing_temp:.1f} °C")
        w = pair_warnings(pair)
        self.warn.set("⚠ " + "\n⚠ ".join(w) if w else "No warnings")

    def on_clear(self):
        self.fwd.set(""); self.rev.set("")
        self.table.delete(*self.table.get_children())
        self.summary.set(""); self.warn.set("")
        self.last_rows = []
        self.plot.clear()
