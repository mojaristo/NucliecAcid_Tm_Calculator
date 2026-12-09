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
        self.ax.set_ylabel("Fraction melted")
        self.ax.set_ylim(-0.02, 1.02)
        self.ax.grid(alpha=0.3)

    def draw_curves(self, curves, tms=None):
        """curves: list of (label, temps, fraction_melted)."""
        self.ax.clear()
        self._style()
        for label, t, f in curves:
            line, = self.ax.plot(t, f, label=label)
        for (label, _, _), tm in zip(curves, tms or []):
            self.ax.axvline(tm, ls="--", lw=0.8, color="gray")
        if len(curves) > 1:
            self.ax.legend()
        self.fig.tight_layout()
        self.canvas.draw_idle()

    def clear(self):
        self.ax.clear()
        self._style()
        self.canvas.draw_idle()

    def save_png(self):
        path = filedialog.asksaveasfilename(defaultextension=".png",
                                            filetypes=[("PNG", "*.png")])
        if path:
            self.fig.savefig(path, dpi=200)
