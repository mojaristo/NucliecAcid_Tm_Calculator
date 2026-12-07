import tkinter as tk
from tkinter import ttk

from gui.primer_pair_tab import PrimerPairTab
from gui.single_tab import SinglePrimerTab
from gui.hairpin_tab import HairpinTab


class App(tk.Tk):
    def __init__(self):
        super().__init__()
        self.title("Nucleic Acid Tm Calculator")
        self.geometry("1050x760")
        self.status = tk.StringVar(value="Ready")
        ttk.Label(self, textvariable=self.status, anchor="w").pack(side="bottom", fill="x")
        nb = ttk.Notebook(self)
        nb.pack(fill="both", expand=True)
        nb.add(PrimerPairTab(nb, self.status.set), text="Primer Pair")
        nb.add(SinglePrimerTab(nb, self.status.set), text="Single Primer")
        nb.add(HairpinTab(nb, self.status.set), text="RNA Hairpin")
