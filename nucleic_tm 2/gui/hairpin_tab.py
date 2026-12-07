from tkinter import ttk


class HairpinTab(ttk.Frame):
    """Placeholder: the engine has no hairpin function yet (models.HairpinResult
    exists but nothing computes it). Replace with a BaseTab subclass when
    Person A adds one, same pattern as single_tab.py."""

    def __init__(self, parent, set_status=None):
        super().__init__(parent, padding=20)
        ttk.Label(self, text="RNA Hairpin: coming soon", font=("TkDefaultFont", 14, "bold")).pack(anchor="w")
        ttk.Label(self, justify="left", text=(
            "Waiting on the engine: needs a hairpin function that returns a HairpinResult\n"
            "(tm, dH, dS, dG) plus RNA nearest-neighbor parameters.")).pack(anchor="w", pady=8)
