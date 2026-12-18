"""Shared style for the report figures (Inter font, soft surfaces, one accent colour).
Run any fig_*.py from this folder: python3 fig_forest.py
Numbers are typed in from milestone2/results/ (see milestone2/README.md for the source of each)."""
import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

for f in font_manager.findSystemFonts():
    if "Inter" in f:
        try:
            font_manager.fontManager.addfont(f)
        except Exception:
            pass
plt.rcParams.update({
    "font.family": "Inter",
    "font.size": 7.5,
    "svg.fonttype": "none",
    "axes.unicode_minus": True,
})

INK = "#191919"
INK2 = "#666666"
HAIR = "#d4d4d4"
SURFACE = "#ffffff"
TINT = "#f5f6f8"          # neutral card fill
BLUE = "#257de0"           # series 1
BLUE_TINT = "#eaf2fc"
ORANGE = "#f47230"         # series 2
ORANGE_TINT = "#fef0e8"
VIOLET = "#6a4ce2"         # series 7
VIOLET_TINT = "#f0edfc"
GOOD = "#0aac23"
CRITICAL = "#dc3c3d"
WARNING = "#c98a00"        # darker step of warning so the label text stays legible
GRAYMARK = "#a3a3a3"


def canvas(w_in, h_in):
    """Axes in 0.01-inch units, origin bottom-left."""
    fig = plt.figure(figsize=(w_in, h_in))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, w_in * 100)
    ax.set_ylim(0, h_in * 100)
    ax.axis("off")
    return fig, ax


def card(ax, x, y, w, h, fill=TINT, edge=None, lw=0.8, r=8, z=2):
    p = FancyBboxPatch((x, y), w, h, boxstyle=f"round,pad=0,rounding_size={r}",
                       facecolor=fill, edgecolor=edge or fill, linewidth=lw, zorder=z)
    ax.add_patch(p)
    return p


def arrow(ax, p0, p1, color=INK2, lw=1.1, rad=0.0, ms=8, z=3, shrink=0):
    a = FancyArrowPatch(p0, p1, connectionstyle=f"arc3,rad={rad}", arrowstyle="-|>",
                        mutation_scale=ms, linewidth=lw, color=color, zorder=z,
                        shrinkA=shrink, shrinkB=shrink, joinstyle="miter", capstyle="butt")
    ax.add_patch(a)
    return a


OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "figures", "report")


def save(fig, name):
    os.makedirs(OUT, exist_ok=True)
    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(OUT, f"{name}.{ext}"), dpi=300, facecolor=SURFACE)
