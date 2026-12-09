import tkinter as tk
from tkinter import ttk

from gui.base_tab import BaseTab
from gui.checks import primer_warnings
from gui.io_utils import primer_row


class SinglePrimerTab(BaseTab):
    def build_inputs(self):
        ttk.Label(self.inputs, text="Sequence (5'→3')").grid(row=0, column=0, columnspan=2, sticky="w")
        self.seq = tk.StringVar()
        ttk.Entry(self.inputs, textvariable=self.seq, width=34).grid(row=1, column=0, columnspan=2)
        self.add_conditions(2)

    def build_results(self):
        self.out = tk.StringVar()
        ttk.Label(self.results, textvariable=self.out, justify="left").pack(anchor="w")
        self.warn = tk.StringVar()
        ttk.Label(self.results, textvariable=self.warn, foreground="#b45309",
                  justify="left", wraplength=900).pack(anchor="w")

    def run(self):
        eng = self.engine()
        r = eng.analyze_primer(self.seq.get())
        t, f = eng.melting_curve(r.sequence)
        self.out.set(f"Length {r.length} nt    GC {r.gc_content:.0f}%    Tm {r.tm:.1f} °C\n"
                     f"ΔH {r.dH:.1f} kcal/mol    ΔS {r.dS:.1f} cal/mol·K    "
                     f"ΔG37 {r.dG:.2f} kcal/mol")
        w = primer_warnings("Primer", r)
        self.warn.set("⚠ " + "\n⚠ ".join(w) if w else "No warnings")
        self.last_rows = [primer_row("Single Primer", "Primer", r, eng.conditions)]
        self.plot.draw_curves([("Primer", t, f)], [r.tm])

    def on_clear(self):
        self.seq.set(""); self.out.set(""); self.warn.set("")
        self.last_rows = []
        self.plot.clear()
