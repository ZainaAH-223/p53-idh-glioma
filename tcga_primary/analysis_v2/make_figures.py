#!/usr/bin/env python3
"""Figures for the v2 TCGA README. Values taken from tcga_v2_log.txt."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from pathlib import Path

OUT = Path("/mnt/user-data/outputs/p53_v2/figures")
OUT.mkdir(parents=True, exist_ok=True)

BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"
GREY, INK, SOFT, RULE = "#9c9c9c", "#191919", "#666666", "#d8d8d8"

plt.rcParams.update({
    "font.size": 10.5, "axes.edgecolor": SOFT, "axes.labelcolor": SOFT,
    "xtick.color": SOFT, "ytick.color": INK, "text.color": INK,
    "figure.facecolor": "white", "axes.facecolor": "white",
})

# ---------------------------------------------------------------- figure 1
# gene, beta, lo, hi, class
GENES = [
    ("TIGAR",   -1.083, -1.310, -0.856, "hold"),
    ("GADD45A", -1.053, -1.318, -0.789, "none"),
    ("SLC7A11", -0.957, -1.297, -0.616, "repress"),
    ("BAX",     -0.729, -0.977, -0.481, "none"),
    ("BBC3",    -0.246, -0.556,  0.065, "fall"),
    ("MDM2",    -0.202, -0.406,  0.003, "hold"),
    ("PMAIP1",  -0.102, -0.357,  0.153, "fall"),
    ("SESN2",   -0.068, -0.406,  0.270, "none"),
    ("GLS2",    -0.039, -0.147,  0.068, "none"),
    ("SESN1",    0.082, -0.187,  0.351, "none"),
    ("CDKN1A",   0.280, -0.001,  0.561, "fall"),
]
COL = {"fall": BLUE, "hold": ORANGE, "repress": AQUA, "none": GREY}
KEY = [("fall", "lost in 3KR — should fall"),
       ("hold", "retained in 3KR — should hold"),
       ("repress", "repressed by p53 — a fall means intact"),
       ("none", "not tested in 3KR")]

fig, ax = plt.subplots(figsize=(9.4, 5.6))
for i, (g, b, lo, hi, cls) in enumerate(GENES):
    y = len(GENES) - 1 - i
    ax.plot([lo, hi], [y, y], color=COL[cls], lw=2, alpha=0.55,
            solid_capstyle="round", zorder=2)
    ax.plot([b], [y], "o", ms=9, color=COL[cls], zorder=3,
            markeredgecolor="white", markeredgewidth=1.5)
for g, b, lab in (("TIGAR", -1.083, "−1.08"), ("CDKN1A", 0.280, "+0.28")):
    y = len(GENES) - 1 - [x[0] for x in GENES].index(g)
    ax.annotate(lab, (b, y), textcoords="offset points", xytext=(0, 11),
                ha="center", fontsize=10, fontweight="bold", color=INK)

ax.axvline(0, color=SOFT, lw=1.2, zorder=1)
ax.set_yticks(range(len(GENES)))
ax.set_yticklabels([g for g, *_ in GENES][::-1], fontsize=11)
ax.set_xlabel("IDH-mutant effect on expression  (z, 95% CI)", fontsize=10.5)
ax.set_xlim(-1.5, 0.72)
ax.set_ylim(-0.7, len(GENES) - 0.3)
ax.grid(axis="x", color=RULE, lw=0.8, zorder=0)
ax.set_axisbelow(True)
for s in ("top", "right", "left"):
    ax.spines[s].set_visible(False)
ax.tick_params(axis="y", length=0)
ax.set_title("The genes that should fall don’t; the one that should hold falls most",
             fontsize=13.5, fontweight="bold", loc="left", pad=26, color=INK)
ax.text(0, 1.045, "Adjusted IDH-mutant effect per gene · TCGA, TP53-wild-type, n = 343",
        transform=ax.transAxes, fontsize=10, color=SOFT)
ax.legend(handles=[Line2D([], [], marker="o", ls="", ms=8, color=COL[c], label=l)
                   for c, l in KEY],
          loc="upper center", bbox_to_anchor=(0.5, -0.13), ncol=2,
          frameon=False, fontsize=9.5, handletextpad=0.5, columnspacing=1.6)
fig.tight_layout()
fig.savefig(OUT / "fig1_per_gene.png", dpi=200, bbox_inches="tight")
plt.close(fig)

# ---------------------------------------------------------------- figure 2
ROWS = [
    ("Canonical arm",  (-0.342, -0.495, -0.189), (-0.342, -0.495, -0.189)),
    ("Metabolic arm",  (-0.030, -0.153,  0.092), (-0.413, -0.543, -0.284)),
    ("Contrast\n(selectivity)", (-0.311, -0.458, -0.164), (0.071, -0.073, 0.215)),
]
fig, ax = plt.subplots(figsize=(9.4, 3.9))
off = 0.17
for i, (lab, contract, noflip) in enumerate(ROWS):
    y = len(ROWS) - 1 - i
    for (b, lo, hi), c, dy in ((contract, BLUE, off), (noflip, ORANGE, -off)):
        ax.plot([lo, hi], [y + dy, y + dy], color=c, lw=2, alpha=0.55,
                solid_capstyle="round", zorder=2)
        ax.plot([b], [y + dy], "o", ms=9, color=c, zorder=3,
                markeredgecolor="white", markeredgewidth=1.5)
        ax.annotate(f"{b:+.3f}", (b, y + dy), textcoords="offset points",
                    xytext=(0, 10 if dy > 0 else -17), ha="center",
                    fontsize=9.5, color=INK)

ax.axvline(0, color=SOFT, lw=1.2, zorder=1)
ax.set_yticks(range(len(ROWS)))
ax.set_yticklabels([r[0] for r in ROWS][::-1], fontsize=11)
ax.set_xlabel("IDH-mutant effect  (z, 95% CI)", fontsize=10.5)
ax.set_xlim(-0.62, 0.30)
ax.set_ylim(-0.85, len(ROWS) - 0.42)
ax.grid(axis="x", color=RULE, lw=0.8, zorder=0)
ax.set_axisbelow(True)
for s in ("top", "right", "left"):
    ax.spines[s].set_visible(False)
ax.tick_params(axis="y", length=0)
ax.set_title("Selectivity exists only when SLC7A11’s sign is flipped",
             fontsize=13.5, fontweight="bold", loc="left", pad=26, color=INK)
ax.text(0, 1.07, "The canonical arm is identical either way; only the metabolic arm moves",
        transform=ax.transAxes, fontsize=10, color=SOFT)
ax.legend(handles=[Line2D([], [], marker="o", ls="", ms=8, color=BLUE,
                          label="contract: SLC7A11 sign-flipped"),
                   Line2D([], [], marker="o", ls="", ms=8, color=ORANGE,
                          label="sensitivity (b): not flipped")],
          loc="upper center", bbox_to_anchor=(0.5, -0.22), ncol=2,
          frameon=False, fontsize=9.5, handletextpad=0.5, columnspacing=2.0)
fig.tight_layout()
fig.savefig(OUT / "fig2_sign_flip.png", dpi=200, bbox_inches="tight")
plt.close(fig)
print("wrote", OUT / "fig1_per_gene.png")
print("wrote", OUT / "fig2_sign_flip.png")
