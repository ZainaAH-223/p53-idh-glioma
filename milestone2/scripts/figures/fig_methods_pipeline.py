from report_style import *
from matplotlib.patches import Circle

W = 7.2
fig, ax = canvas(W, 2.45)
X0, X1 = 14, 706

def panel(letter, y, text):
    ax.text(X0, y, letter, ha="left", va="center", fontsize=11, color=INK, fontweight="bold")
    label(X0 + 20, y, text)

def label(x, y, text):
    ax.text(x, y, text, ha="left", va="center", fontsize=6.6, color=INK2,
            fontweight="semibold")

def check_icon(cx, cy, color):
    ax.add_patch(Circle((cx, cy), 9, facecolor=color, edgecolor="none", zorder=4))
    ax.plot([cx - 4.2, cx - 1.2, cx + 4.5], [cy + 0.2, cy - 3.2, cy + 3.6],
            color="white", lw=1.3, solid_capstyle="round", solid_joinstyle="round", zorder=5)

def cross_icon(cx, cy, color):
    ax.add_patch(Circle((cx, cy), 9, facecolor=color, edgecolor="none", zorder=4))
    for s in (1, -1):
        ax.plot([cx - 3.6, cx + 3.6], [cy - 3.6 * s, cy + 3.6 * s], color="white", lw=1.3,
                solid_capstyle="round", zorder=5)

def bang_icon(cx, cy, color):
    ax.add_patch(Circle((cx, cy), 9, facecolor=color, edgecolor="none", zorder=4))
    ax.text(cx, cy - 0.4, "!", ha="center", va="center", fontsize=8, color="white",
            fontweight="bold", zorder=5)

# ---------------- pipeline row ----------------
panel("A", 228, "HOW THE SCORES ARE BUILT AND TESTED")
steps = [
    ("Score each arm", ["z-score each gene within", "its cohort, flip SLC7A11,", "average into canonical", "and metabolic scores"]),
    ("TP53-wild-type only", ["p53 output only means", "something where TP53", "itself is intact"]),
    ("Adjusted regression", ["OLS, HC3 robust SE", "age, sex, grade,", "proliferation and", "neuronal covariates"]),
    ("Selectivity test", ["IDH effect on the", "canonical \u2212 metabolic", "contrast: the core", "selective-loss claim"]),
]
gap = 22
cw = (X1 - X0 - 3 * gap) / 4
cy0, ch = 104, 104
for i, (title, lines) in enumerate(steps):
    x = X0 + i * (cw + gap)
    card(ax, x, cy0, cw, ch, fill=TINT)
    ax.add_patch(Circle((x + 18, cy0 + ch - 19), 9, facecolor=BLUE, edgecolor="none", zorder=4))
    ax.text(x + 18, cy0 + ch - 19.4, str(i + 1), ha="center", va="center", fontsize=7,
            color="white", fontweight="bold", zorder=5)
    ax.text(x + 34, cy0 + ch - 19, title, ha="left", va="center", fontsize=8,
            color=INK, fontweight="semibold", zorder=5)
    for j, ln in enumerate(lines):
        ax.text(x + 12, cy0 + ch - 44 - j * 13.5, ln, ha="left", va="center",
                fontsize=7, color=INK2, zorder=5)
    if i < 3:
        arrow(ax, (x + cw + 5, cy0 + ch / 2), (x + cw + gap - 5, cy0 + ch / 2),
              color=INK2, lw=1.0, ms=7)

# ---------------- gene-set strip ----------------
sy, sh = 46, 32
half = (X1 - X0 - 12) / 2
card(ax, X0, sy, half, sh, fill=BLUE_TINT, r=6)
ax.text(X0 + 12, sy + sh / 2, "Canonical arm", ha="left", va="center", fontsize=7,
        color=INK, fontweight="semibold", zorder=5)
ax.text(X0 + 92, sy + sh / 2, "CDKN1A \u00b7 MDM2 \u00b7 BAX \u00b7 BBC3 \u00b7 PMAIP1 \u00b7 GADD45A",
        ha="left", va="center", fontsize=6.8, color=INK2, zorder=5)
mx = X0 + half + 12
card(ax, mx, sy, half, sh, fill=ORANGE_TINT, r=6)
ax.text(mx + 12, sy + sh / 2, "Metabolic arm", ha="left", va="center", fontsize=7,
        color=INK, fontweight="semibold", zorder=5)
ax.text(mx + 92, sy + sh / 2, "TIGAR \u00b7 GLS2 \u00b7 SESN1 \u00b7 SESN2 \u00b7 SLC7A11*",
        ha="left", va="center", fontsize=6.8, color=INK2, zorder=5)

ax.text(X1, 16, "* p53 represses SLC7A11, so its sign is flipped before averaging",
        ha="right", va="center", fontsize=6, color=INK2)
save(fig, "fig1A_pipeline")

# ---------------- panel B: gate ----------------
fig, ax = canvas(W, 2.25)
panel("B", 207, "LOCKED GATE  \u00b7  fixed before any cohort was analysed, applied identically to all three")
gy, gh = 10, 178
card(ax, X0, gy, X1 - X0, gh, fill="#ffffff", edge=HAIR, lw=0.8, r=8)

crit = [
    ("P1.1", "Canonical score lower in IDH-mutant tumours  (\u03b2 < 0, p < 0.05)"),
    ("P1.2", "IDH effect on the canonical \u2212 metabolic contrast  (\u03b2 < 0, p < 0.05)"),
    ("P1.3", "Effect size large enough  (|\u03b2| \u2265 0.20)"),
    ("P1.4", "Canonical effect larger than the metabolic effect"),
]
ry = gy + gh - 28
for code, text in crit:
    card(ax, X0 + 16, ry - 10, 40, 20, fill=BLUE_TINT, r=5, z=3)
    ax.text(X0 + 36, ry - 0.4, code, ha="center", va="center", fontsize=6.8, color=BLUE,
            fontweight="bold", zorder=5)
    ax.text(X0 + 68, ry, text, ha="left", va="center", fontsize=7.2, color=INK, zorder=5)
    ry -= 31
ax.plot([X0 + 16, 470], [ry + 13, ry + 13], color=HAIR, lw=0.6, zorder=3)
bang_icon(X0 + 36, ry - 6, WARNING)
ax.text(X0 + 68, ry - 6, "Override: fewer than 5 IDH-mutant, TP53-WT tumours \u2192 uninterpretable",
        ha="left", va="center", fontsize=7.2, color=INK, zorder=5)

# divider + verdicts
dx = 488
ax.plot([dx, dx], [gy + 16, gy + gh - 16], color=HAIR, lw=0.6, zorder=3)
verdicts = [
    (check_icon, GOOD, "PASS", "all four criteria met"),
    (cross_icon, CRITICAL, "FAIL", "any criterion missed"),
    (bang_icon, WARNING, "UNINTERPRETABLE", "override triggered"),
]
vy = gy + gh - 40
for icon, col, lab, sub in verdicts:
    icon(dx + 28, vy, col)
    ax.text(dx + 46, vy + 6, lab, ha="left", va="center", fontsize=7.4, color=INK,
            fontweight="semibold", zorder=5)
    ax.text(dx + 46, vy - 8, sub, ha="left", va="center", fontsize=6.8, color=INK2, zorder=5)
    vy -= 50

save(fig, "fig1B_gate")
print("ok")
