"""Shared layout: inputs (left), plot (right), results (bottom), buttons."""
import tkinter as tk
from tkinter import ttk, filedialog, messagebox

from tmcalc.errors import TmCalcError
from tmcalc.models import Conditions
from tmcalc.thermo import ThermoEngine

from gui.io_utils import export_csv
from gui.plots import MeltingPlot


class BaseTab(ttk.Frame):
    def __init__(self, parent, set_status=None):
        super().__init__(parent, padding=8)
        self.set_status = set_status or (lambda msg: None)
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
    def run(self): ...        # the real work; may raise TmCalcError / ValueError
    def on_clear(self): ...

    def on_calculate(self):
        """Runs the calculation and shows any input error in a pop-up."""
        try:
            self.run()
            self.set_status("Done")
        except (TmCalcError, ValueError) as e:  # TmCalcError is a ValueError
            messagebox.showerror("Input error", str(e))
            self.set_status("Input error")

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
            self.set_status(f"Saved {path}")

    def add_conditions(self, row):
        """Adds the conditions box and creates the string variables."""
        box = ttk.LabelFrame(self.inputs, text="Conditions", padding=6)
        box.grid(row=row, column=0, columnspan=2, sticky="ew", pady=6)
        d = Conditions()  # defaults come from the engine
        self.na = tk.StringVar(value=str(d.na_mM))
        self.mg = tk.StringVar(value=str(d.mg_mM))
        self.dntp = tk.StringVar(value=str(d.dntp_mM))
        self.primer = tk.StringVar(value=str(d.primer_nM))
        self.template = tk.StringVar(value=str(d.template_nM))
        fields = [("Na+ (mM)", self.na), ("Mg2+ (mM)", self.mg),
                  ("dNTPs (mM)", self.dntp), ("Primer (nM)", self.primer),
                  ("Template (nM, 0 = ignore)", self.template)]
        for i, (lbl, var) in enumerate(fields):
            ttk.Label(box, text=lbl).grid(row=i, column=0, sticky="w")
            ttk.Entry(box, textvariable=var, width=8).grid(row=i, column=1, pady=1)

    def read_conditions(self):
        """Turns the entry boxes into a Conditions object (validates itself)."""
        try:
            return Conditions(na_mM=float(self.na.get()), mg_mM=float(self.mg.get()),
                              dntp_mM=float(self.dntp.get()),
                              primer_nM=float(self.primer.get()),
                              template_nM=float(self.template.get()))
        except ValueError as e:
            if "could not convert" in str(e):
                raise ValueError("Conditions must be numbers.") from e
            raise

    def engine(self):
        return ThermoEngine(self.read_conditions())
