import tkinter as tk
from tkinter import ttk, messagebox

from core.api import hairpin_tm, melting_curve
from core.sequences import clean_sequence
from gui.base_tab import BaseTab


class HairpinTab(BaseTab):
    def build_inputs(self):
        ttk.Label(self.inputs, text="RNA sequence (5'→3')").grid(row=0, column=0, columnspan=2, sticky="w")
        self.seq = tk.StringVar()
        ttk.Entry(self.inputs, textvariable=self.seq, width=34).grid(row=1, column=0, columnspan=2)
        self.stem_start = self.add_field("Stem start (1-based)", 1, 2)
        self.stem_end = self.add_field("Stem end (1-based)", 8, 3)
        self.add_conditions(4)
        self.kind.set("RNA")

    def build_results(self):
        self.out = tk.StringVar()
        ttk.Label(self.results, textvariable=self.out, justify="left").pack(anchor="w")

    def on_calculate(self):
        try:
            s = clean_sequence(self.seq.get(), "RNA")
            a, b = int(self.stem_start.get()), int(self.stem_end.get())
            na = float(self.na.get())
            if not (1 <= a < b <= len(s)):
                raise ValueError("Stem range must satisfy 1 <= start < end <= length.")
        except ValueError as e:
            messagebox.showerror("Input error", str(e)); return
        d = hairpin_tm(s, (a, b), na)
        self.out.set(f"Tm {d['tm']:.1f} °C   ΔH {d['dH']:.1f}   ΔS {d['dS']:.1f}   ΔG37 {d['dG37']:.2f}")
        self.last_rows = [self.make_row("RNA Hairpin", f"Hairpin stem {a}-{b}", s, d)]
        t, f = melting_curve(d["dH"], d["dS"], 0)
        self.plot.draw_curves([("Hairpin", t, f)], [d["tm"]])

    def on_clear(self):
        self.seq.set(""); self.out.set(""); self.plot.clear()
