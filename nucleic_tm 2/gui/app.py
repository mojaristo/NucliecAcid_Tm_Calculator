import tkinter as tk
from tkinter import ttk

from gui.duplex_tab import DuplexTab
from gui.primer_pair_tab import PrimerPairTab
from gui.hairpin_tab import HairpinTab


class App(tk.Tk):
    def __init__(self):
        super().__init__()
        self.title("Nucleic Acid Tm Calculator")
        self.geometry("1000x760")
        nb = ttk.Notebook(self)
        nb.pack(fill="both", expand=True)
        nb.add(PrimerPairTab(nb), text="Primer Pair")
        nb.add(DuplexTab(nb), text="Single Duplex")
        nb.add(HairpinTab(nb), text="RNA Hairpin")
        self.status = tk.StringVar(value="Ready")
        ttk.Label(self, textvariable=self.status, anchor="w").pack(fill="x")
