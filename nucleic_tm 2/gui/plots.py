import tkinter as tk
from tkinter import ttk, filedialog

from matplotlib.figure import Figure
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg


class MeltingPlot(ttk.Frame):
    def __init__(self, parent):
        super().__init__(parent)
        self.fig = Figure(figsize=(5, 3.5), dpi=100)
        self.ax = self.fig.add_subplot(111)
        self._style()
        self.canvas = FigureCanvasTkAgg(self.fig, master=self)
        self.canvas.get_tk_widget().pack(fill="both", expand=True)

    def _style(self):
        self.ax.set_xlabel("Temperature (°C)")
        self.ax.set_ylabel("Fraction bound/folded")
        self.ax.set_ylim(0, 1.05)

    def draw_curves(self, curves, tms=None):
        """curves: list of (label, temps, fracs)."""
        self.ax.clear()
        self._style()
        for label, t, f in curves:
            self.ax.plot(t, f, label=label)
        for tm in (tms or []):
            self.ax.axvline(tm, ls="--", lw=0.8, color="gray")
        if len(curves) > 1:
            self.ax.legend()
        self.canvas.draw_idle()

    def clear(self):
        self.ax.clear()
        self._style()
        self.canvas.draw_idle()

    def save_png(self):
        path = filedialog.asksaveasfilename(defaultextension=".png")
        if path:
            self.fig.savefig(path, dpi=200)
