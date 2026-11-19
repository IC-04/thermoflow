"""Shared visual system for ThermoFlow figures (matplotlib).

Typography: Helvetica Neue (falls back to Arial / DejaVu Sans on other machines).
Colour jobs (one rule each):
  * categorical entities, fixed order: baseline = blue, optimized = orange, then aqua, yellow
    (validated categorical slots, contrast-checked against the #fcfcfb surface);
  * temperature = sequential single warm hue, light -> dark (never a rainbow);
  * velocity = sequential blue; pressure / viscosity = sequential aqua; solid regions outlined in ink.
Text always uses ink tokens, never the series colour.
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

SURF, INK, INK2, MUTED, GRID = "#fcfcfb", "#151515", "#52514e", "#8a8984", "#e4e3df"
BLUE, ORANGE, AQUA, YELLOW = "#2a78d6", "#eb6834", "#1baf7a", "#eda100"
CAT = [BLUE, ORANGE, AQUA, YELLOW]
DESIGN = {"baseline": BLUE, "optimized": ORANGE}

T_CMAP = LinearSegmentedColormap.from_list(
    "thermo", ["#fdf8f0", "#f9e0b8", "#f6bb7c", "#ee8a4c", "#d9582a", "#b23a1b", "#7f2410"])
U_CMAP = LinearSegmentedColormap.from_list("vel", ["#f4f8fd", "#bcd6f4", "#6aa3e4", "#2a78d6", "#174f97", "#0b2b57"])
A_CMAP = LinearSegmentedColormap.from_list("aqua", ["#f1faf6", "#a9e3cb", "#4cc497", "#1baf7a", "#0f7a54", "#08402c"])
SEQ_BLUE = LinearSegmentedColormap.from_list("hseq", ["#bcd6f4", "#2a78d6", "#0b2b57"])

# material fills for schematics (conceptual)
MAT = {"source": "#c98b5a", "wall": "#cfd3d8", "fluid": "#d7e8f8", "air": "#f2f1ee"}


def setup():
    plt.rcParams.update({
        "font.family": ["Helvetica Neue", "Arial", "DejaVu Sans"],
        "mathtext.fontset": "custom", "mathtext.rm": "Helvetica Neue",
        "mathtext.it": "Helvetica Neue:italic", "mathtext.bf": "Helvetica Neue:bold",
        "figure.facecolor": SURF, "axes.facecolor": SURF, "savefig.facecolor": SURF,
        "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK2,
        "text.color": INK, "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6,
        "axes.spines.top": False, "axes.spines.right": False, "lines.linewidth": 2,
        "font.size": 10, "axes.titlesize": 11, "axes.titleweight": "bold", "axes.titlelocation": "left",
        "axes.labelsize": 10, "legend.frameon": False, "legend.fontsize": 9,
        "xtick.labelsize": 9, "ytick.labelsize": 9, "savefig.dpi": 170, "svg.fonttype": "path", "svg.hashsalt": "thermoflow",
    })


def tag(ax, letter, x=-0.02, y=1.04):
    ax.text(x, y, letter, transform=ax.transAxes, fontsize=12, fontweight="bold", color=INK,
            ha="right", va="bottom")


def caption(fig, text, y=0.005, size=8.6):
    fig.text(0.01, y, text, ha="left", va="bottom", fontsize=size, color=INK2, wrap=True)


def label_box(ax, x, y, text, color=INK2, dx=6, dy=0, ha="left", size=8.6, coords="data"):
    ax.annotate(text, (x, y), xytext=(dx, dy), textcoords="offset points", xycoords=coords,
                color=INK, fontsize=size, va="center", ha=ha,
                bbox=dict(boxstyle="round,pad=0.25", fc=SURF, ec=color, lw=1))


def callout(ax, xy, xytext, text, color=INK, size=9, ha="left", weight="normal"):
    ax.annotate(text, xy, xytext=xytext, textcoords="data", fontsize=size, color=INK, ha=ha, va="center",
                fontweight=weight,
                arrowprops=dict(arrowstyle="-", color=color, lw=0.9, shrinkA=2, shrinkB=2),
                bbox=dict(boxstyle="round,pad=0.3", fc=SURF, ec=color, lw=0.9))


def save(fig, png, svg=True):
    """Write the PNG (used by the PDFs) and, by default, a vector SVG twin in svg/ (used by the README).
    Text is stored as outlines so the SVG looks the same without the font installed; the date stamp
    is dropped so reruns give byte-identical files."""
    png = __import__("pathlib").Path(png)
    fig.savefig(png)
    if svg:
        d = png.parent / "svg"; d.mkdir(exist_ok=True)
        fig.savefig(d / (png.stem + ".svg"), metadata={"Date": None})
