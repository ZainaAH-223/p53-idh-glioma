from report_style import *
from matplotlib.patches import Circle

W, H = 7.2, 2.85
fig, ax = canvas(W, H)
X0, X1 = 14, 706

PX0, PX1 = 206, 420          # plot region (x, in canvas units)
BLO, BHI = -1.25, 0.75       # beta range shown
def bx(b):
    return PX0 + (b - BLO) / (BHI - BLO) * (PX1 - PX0)

C_CI, C_P, C_GATE = 436, 556, 616

def check_icon(cx, cy, color, r=7):
    ax.add_patch(Circle((cx, cy), r, facecolor=color, edgecolor="none", zorder=4))
    ax.plot([cx - 3.3, cx - 0.9, cx + 3.5], [cy + 0.1, cy - 2.6, cy + 2.8],
            color="white", lw=1.1, solid_capstyle="round", solid_joinstyle="round", zorder=5)
def cross_icon(cx, cy, color, r=7):
    ax.add_patch(Circle((cx, cy), r, facecolor=color, edgecolor="none", zorder=4))
    for s in (1, -1):
        ax.plot([cx - 2.8, cx + 2.8], [cy - 2.8 * s, cy + 2.8 * s], color="white", lw=1.1,
                solid_capstyle="round", zorder=5)
def bang_icon(cx, cy, color, r=7):
    ax.add_patch(Circle((cx, cy), r, facecolor=color, edgecolor="none", zorder=4))
    ax.text(cx, cy - 0.3, "!", ha="center", va="center", fontsize=6.6, color="white",
            fontweight="bold", zorder=5)

rows = [
    # name, sub, beta, lo, hi, p, gate
    ("TCGA", "TP53-WT  \u00b7  n = 359", -0.379, -0.524, -0.234, "< 0.001", "pass"),
    ("CPTAC", "TP53-WT  \u00b7  n = 79, 1 IDH-mutant", -2.296, -15.835, 11.244, "0.74", "unint"),
    ("GLASS, primary model", "TP53-WT only  \u00b7  n = 66, 22 IDH-mutant", -0.169, -0.689, 0.350, "0.52", "fail"),
    ("GLASS, all primaries", "TP53 as covariate  \u00b7  n = 118, 40 IDH-mutant", -0.512, -0.853, -0.172, "0.003", "pass"),
]

# header
hy = 262
for x, t, ha in [(X0, "COHORT / MODEL", "left"), ((PX0 + PX1) / 2, "CANONICAL-ARM EFFECT", "center"),
                 (C_CI, "\u03b2  [95% CI]", "left"), (C_P, "p", "left"), (C_GATE, "GATE", "left")]:
    ax.text(x, hy, t, ha=ha, va="center", fontsize=6.4, color=INK2, fontweight="semibold")
ax.plot([X0, X1], [248, 248], color=HAIR, lw=0.7)

RH = 44
top = 226
ys = [top - i * RH for i in range(len(rows))]
for i, y in enumerate(ys):
    if i % 2 == 1:
        card(ax, X0 - 6, y - RH / 2 + 2, X1 - X0 + 12, RH - 4, fill="#f7f7f8", r=5, z=1)

# zero line + grid ticks
ax.plot([bx(0), bx(0)], [ys[-1] - RH / 2 + 4, 248], color="#9a9a9a", lw=0.8,
        linestyle=(0, (2.5, 2)), zorder=2)

for (name, sub, b, lo, hi, p, gate), y in zip(rows, ys):
    ax.text(X0, y + 6, name, ha="left", va="center", fontsize=7.8, color=INK,
            fontweight="semibold", zorder=5)
    ax.text(X0, y - 8, sub, ha="left", va="center", fontsize=6.4, color=INK2, zorder=5)

    off = lo < BLO or hi > BHI
    col = GRAYMARK if gate == "unint" else BLUE
    l, r = max(lo, BLO), min(hi, BHI)
    ax.plot([bx(l), bx(r)], [y, y], color=col, lw=1.6, solid_capstyle="butt", zorder=3)
    if off:
        for edge, inner in ((BLO, BLO + 0.12), (BHI, BHI - 0.12)):
            arrow(ax, (bx(inner), y), (bx(edge) + (-1 if edge == BLO else 1) * 2, y),
                  color=col, lw=1.6, ms=7)
        ax.text(bx(-0.25), y + 10, "interval far wider than axis", ha="center", va="center",
                fontsize=5.8, color=INK2, zorder=5)
    else:
        ax.add_patch(Circle((bx(b), y), 4.6, facecolor=col, edgecolor="white", linewidth=0.9, zorder=4))

    ci = f"{b:.2f}  [{lo:.2f}, {hi:.2f}]" if not off else f"{b:.2f}  [{lo:.1f}, {hi:.1f}]"
    ci = ci.replace("-", "\u2212")
    ax.text(C_CI, y, ci, ha="left", va="center", fontsize=7.2, color=INK, zorder=5)
    ax.text(C_P, y, p, ha="left", va="center", fontsize=7.2, color=INK, zorder=5)
    icon, colr, lab = {"pass": (check_icon, GOOD, "Pass"), "fail": (cross_icon, CRITICAL, "Fail"),
                       "unint": (bang_icon, WARNING, "Uninterpretable")}[gate]
    icon(C_GATE + 7, y, colr)
    ax.text(C_GATE + 20, y, lab, ha="left", va="center", fontsize=7.2, color=INK, zorder=5)

# x axis
ay = ys[-1] - RH / 2 - 2
ax.plot([PX0, PX1], [ay, ay], color="#8a8a8a", lw=0.7)
for t in (-1.0, -0.5, 0.0, 0.5):
    ax.plot([bx(t), bx(t)], [ay, ay - 4], color="#8a8a8a", lw=0.7)
    ax.text(bx(t), ay - 12, f"{t:g}".replace("-", "\u2212"), ha="center", va="center",
            fontsize=6.4, color=INK2)
ax.text((PX0 + PX1) / 2, ay - 28, "\u03b2 for IDH mutation (95% CI)", ha="center", va="center",
        fontsize=6.8, color=INK)
ax.text(bx(-1.2), ay - 42, "\u2190 weaker canonical arm in IDH-mutant", ha="left", va="center",
        fontsize=6, color=INK2)

save(fig, "fig3_cross_cohort_forest")
print("ok")
