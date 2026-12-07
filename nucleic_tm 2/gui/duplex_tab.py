import tkinter as tk
from tkinter import ttk, messagebox

from core.api import duplex_tm, melting_curve
from core.sequences import clean_sequence
from gui.base_tab import BaseTab


class DuplexTab(BaseTab):
    def build_inputs(self):
        ttk.Label(self.inputs, text="Sequence (5'→3')").grid(row=0, column=0, columnspan=2, sticky="w")
        self.seq = tk.StringVar()
        ttk.Entry(self.inputs, textvariable=self.seq, width=34).grid(row=1, column=0, columnspan=2)
        self.add_conditions(2)

    def build_results(self):
        self.out = tk.StringVar(value="")
        ttk.Label(self.results, textvariable=self.out, justify="left").pack(anchor="w")

    def on_calculate(self):
        try:
            s = clean_sequence(self.seq.get(), self.kind.get())
            conc, na = float(self.conc.get()), float(self.na.get())
            mg, dntp = float(self.mg.get()), float(self.dntp.get())
        except ValueError as e:
            messagebox.showerror("Input error", str(e)); return
        d = duplex_tm(s, conc, na, mg, dntp, self.kind.get())
        self.out.set(f"Length {d['length']}  GC {d['gc']:.0f}%  Tm {d['tm']:.1f} °C\n"
                     f"ΔH {d['dH']:.1f}  ΔS {d['dS']:.1f}  ΔG37 {d['dG37']:.2f}")
        self.last_rows = [self.make_row("Single Duplex", "Duplex", s, d)]
        t, f = melting_curve(d["dH"], d["dS"], conc)
        self.plot.draw_curves([("Duplex", t, f)], [d["tm"]])

    def on_clear(self):
        self.seq.set(""); self.out.set(""); self.plot.clear()
