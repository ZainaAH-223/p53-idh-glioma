from report_style import *
from matplotlib.patches import Circle

W, H = 7.2, 3.7
fig, ax = canvas(W, H)
X0, X1 = 14, 706

def node(cx, cy, w, h, name, role):
    card(ax, cx - w / 2, cy - h / 2, w, h, fill=TINT, r=10)
    ax.text(cx, cy + 6, name, ha="center", va="center", fontsize=8.2, color=INK,
            fontweight="semibold", zorder=5)
    ax.text(cx, cy - 9, role, ha="center", va="center", fontsize=6.6, color=INK2, zorder=5)

def bang_icon(cx, cy, color):
    ax.add_patch(Circle((cx, cy), 7.5, facecolor=color, edgecolor="none", zorder=4))
    ax.text(cx, cy - 0.3, "!", ha="center", va="center", fontsize=7, color="white",
            fontweight="bold", zorder=5)

ax.text(X0, 356, "PATH MODEL  \u00b7  CPTAC, n = 75 tumours (6 IDH-mutant)", ha="left",
        va="center", fontsize=6.6, color=INK2, fontweight="semibold")

# nodes
NW, NH = 144, 48
Xc, Yc, Mc = (86, 126), (370, 126), (228, 278)
node(*Xc, NW, NH, "IDH mutation", "exposure")
node(*Mc, NW + 16, NH, "Histone acetylation", "mediator")
node(*Yc, NW, NH, "Canonical p53 score", "outcome")

# a and b: the route through acetylation (accent); c': direct route (muted, dashed)
arrow(ax, (Xc[0] + 30, Yc[1] + NH / 2 + 3), (Mc[0] - 52, Mc[1] - NH / 2 - 3), color=BLUE, lw=1.6, ms=9)
arrow(ax, (Mc[0] + 52, Mc[1] - NH / 2 - 3), (Yc[0] - 30, Yc[1] + NH / 2 + 3), color=BLUE, lw=1.6, ms=9)
d = FancyArrowPatch((Xc[0] + NW / 2 + 4, Xc[1]), (Yc[0] - NW / 2 - 4, Yc[1]),
                    arrowstyle="-|>", mutation_scale=9, linewidth=1.3, color=GRAYMARK,
                    linestyle=(0, (3, 2.5)), zorder=3)
ax.add_patch(d)

def coef(x, y, head, sub, ha):
    ax.text(x, y + 7, head, ha=ha, va="center", fontsize=8.4, color=INK, fontweight="semibold", zorder=5)
    ax.text(x, y - 8, sub, ha=ha, va="center", fontsize=6.9, color=INK2, zorder=5)

coef(132, 214, "a = +1.10", "p = 0.036", "right")
coef(324, 214, "b = \u22120.30", "p = 0.0023", "left")
coef(228, 150, "direct  c\u2032 = \u22120.65", "p = 0.16, not significant", "center")

# total effect strip
card(ax, 40, 34, 376, 36, fill=TINT, r=8)
ax.text(228, 52, "Total effect, no mediator:   c = \u22120.98,   p = 0.044", ha="center",
        va="center", fontsize=7.4, color=INK, zorder=5)

# ---------------- summary card ----------------
cx0, cw = 452, X1 - 452
card(ax, cx0, 64, cw, 278, fill="#ffffff", edge=HAIR, lw=0.8, r=10)
px = cx0 + 18
ax.text(px, 318, "INDIRECT EFFECT  (a \u00d7 b)", ha="left", va="center", fontsize=6.6,
        color=INK2, fontweight="semibold", zorder=5)
ax.text(px - 2, 280, "\u22120.33", ha="left", va="center", fontsize=24, color=INK,
        fontweight="semibold", zorder=5)
ax.text(px, 246, "95% bootstrap CI  [\u22120.81, \u22120.02]", ha="left", va="center",
        fontsize=7.2, color=INK, zorder=5)
ax.text(px, 226, "About a third of the total IDH effect", ha="left", va="center",
        fontsize=7, color=INK2, zorder=5)
ax.text(px, 212, "runs through histone acetylation", ha="left", va="center",
        fontsize=7, color=INK2, zorder=5)

ax.plot([px, X1 - 18], [190, 190], color=HAIR, lw=0.6, zorder=4)
ax.text(px, 172, "ROBUSTNESS CHECK", ha="left", va="center", fontsize=6.6, color=INK2,
        fontweight="semibold", zorder=5)
ax.text(px, 152, "+ tissue-composition covariates", ha="left", va="center", fontsize=7.2,
        color=INK, zorder=5)
ax.text(px, 137, "(immune, vascular, normal brain)", ha="left", va="center", fontsize=6.8,
        color=INK2, zorder=5)
ax.text(px, 116, "indirect = \u22120.09,  CI [\u22120.41, 0.11]", ha="left", va="center",
        fontsize=7.2, color=INK, zorder=5)
bang_icon(px + 7, 95, WARNING)
ax.text(px + 20, 95, "interval crosses zero", ha="left", va="center", fontsize=7,
        color=INK, zorder=5)


save(fig, "fig2_cptac_mediation")
print("ok")
