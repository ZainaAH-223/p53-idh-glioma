#!/usr/bin/env python3
"""Per-gene forest slide: unadjusted IDH effect on each contract gene."""
from pathlib import Path
from style import *

# (gene, beta, p-label, arm, note)  -- UNADJUSTED, covariate ladder output
GROUPS = [
    ("CANONICAL ARM", "3KR loses these targets", ORANGE, [
        ("GADD45A", -1.457, "p = 9e−74",  None),
        ("BAX",     -1.433, "p = 2e−56",  None),
        ("MDM2",    -0.760, "p = 1e−10",  None),
        ("BBC3 / PUMA", -0.327, "p = 0.001", None),
        ("CDKN1A / p21", -0.199, "p = 0.019", "barely moves"),
        ("PMAIP1 / NOXA", +0.014, "p = 0.89", "does not move"),
    ]),
    ("METABOLIC ARM", "3KR keeps these targets", TEAL, [
        ("TIGAR",   -1.372, "p = 1e−72",  ">falls hardest of all 11"),
        ("SESN2",   -0.491, "p = 4e−06",  None),
        ("SLC7A11", -0.066, "p = 0.56",   "no raw difference"),
        ("SESN1",   +0.468, "p = 1e−06",  None),
        ("GLS2",    +0.746, "p = 2e−14",  None),
    ]),
]

PX0, PX1 = 820, 1560
DMIN, DMAX = -1.6, 1.0
SCALE = (PX1 - PX0) / (DMAX - DMIN)
def X(v): return PX0 + (v - DMIN) * SCALE
ZERO = X(0)
TOP, STEP, GAP, BARH = 326, 42, 44, 18

rows, y = [], TOP
plot_top = TOP - 40
for gname, gsub, gcol, genes in GROUPS:
    rows.append(('hdr', y, gname, gsub, gcol))
    y += GAP
    for g in genes:
        rows.append(('bar', y, g, gcol, None))
        y += STEP
    y += 14
plot_bot = y - STEP - 14 + 30

bars, labels, heads = [], [], []
for kind, yy, a, b, c in rows:
    if kind == 'hdr':
        heads.append(
            f'<div style="position:absolute;right:{1920-PX0+30}px;top:{yy-26:.0f}px;'
            f'text-align:right;font-size:20px;font-weight:700;color:{c};'
            f'letter-spacing:.06em;">{a}</div>'
            f'<div style="position:absolute;left:{PX0+8}px;top:{yy-24:.0f}px;'
            f'font-size:18px;color:{MUTE};font-style:italic;">{b}</div>')
        continue
    gene, beta, plab, note = a
    col = b
    x0, x1 = (X(beta), ZERO) if beta < 0 else (ZERO, X(beta))
    w = max(x1 - x0, 3)
    bars.append(f'<div style="position:absolute;left:{x0:.1f}px;top:{yy-BARH/2:.0f}px;'
                f'width:{w:.1f}px;height:{BARH}px;border-radius:5px;background:{col};"></div>')
    labels.append(f'<div style="position:absolute;right:{1920-PX0+30}px;top:{yy-16:.0f}px;'
                  f'text-align:right;font-size:22px;color:{INK};">{gene}</div>')
    btxt = ("−" if beta < 0 else "+") + f"{abs(beta):.2f}"
    labels.append(f'<div style="position:absolute;left:1590px;top:{yy-16:.0f}px;width:92px;'
                  f'text-align:right;font-size:22px;font-weight:700;color:{NAVY};">{btxt}</div>')
    labels.append(f'<div style="position:absolute;left:1700px;top:{yy-14:.0f}px;'
                  f'font-size:18px;color:{MUTE};">{plab}</div>')
    if note:
        force_r = note.startswith(">")
        note = note.lstrip(">")
        right_side = force_r or beta >= 0
        nx = (x1 + 14) if right_side else (x0 - 14)
        align = "left" if right_side else "right"
        off = f'left:{nx:.0f}px;' if right_side else f'right:{1920-nx:.0f}px;'
        labels.append(f'<div style="position:absolute;{off}top:{yy-13:.0f}px;'
                      f'font-size:17px;font-style:italic;color:{MUTE};text-align:{align};'
                      f'white-space:nowrap;">{note}</div>')

ticks = []
for t in [-1.5, -1.0, -0.5, 0.0, 0.5, 1.0]:
    ticks.append(f'<div style="position:absolute;left:{X(t):.1f}px;top:{plot_top}px;width:1px;'
                 f'height:{plot_bot-plot_top}px;background:{GREYLN};opacity:.45;"></div>')
    lab = ("−" if t < 0 else "") + f"{abs(t):.1f}"
    ticks.append(f'<div style="position:absolute;left:{X(t)-40:.0f}px;top:{plot_bot+12}px;'
                 f'width:80px;text-align:center;font-size:19px;color:{MUTE};">{lab}</div>')
zero = (f'<div style="position:absolute;left:{ZERO:.1f}px;top:{plot_top}px;width:0;'
        f'height:{plot_bot-plot_top}px;border-left:2px dashed {NAVY};opacity:.65;"></div>')

HTML = head(h1=56) + f"""
<div style="position:absolute;left:92px;top:66px;width:1180px;">
  <h1>Inside the arms, the genes don’t<br>follow the 3KR model</h1>
  <div style="margin-top:18px;font-size:23px;color:{MUTE};line-height:1.45;">
    Unadjusted IDH-mutant minus IDH-wild-type difference, one gene at a time.<br>
    TCGA, TP53-wild-type, n&nbsp;=&nbsp;370. Expression in z units, no signs applied;<br>
    bars left of zero are lower in IDH-mutant tumours.
  </div>
</div>

<div style="position:absolute;left:1588px;top:{TOP-78}px;width:97px;text-align:right;
  font-size:18px;color:{MUTE};letter-spacing:.03em;">EFFECT</div>

{''.join(ticks)}{zero}{''.join(bars)}{''.join(heads)}{''.join(labels)}



<div style="position:absolute;left:92px;bottom:46px;width:1720px;font-size:21px;
  line-height:1.5;color:{INK};">
  <span style="color:{NAVY};font-weight:700;">What this says.</span>
  At arm level the prediction holds: canonical averages
  <span style="font-weight:700;">−0.69</span> against metabolic
  <span style="font-weight:700;">−0.14</span>. At gene level it does not.
  <span style="font-weight:600;">CDKN1A</span> and <span style="font-weight:600;">NOXA</span>,
  the two targets 3KR most clearly loses, barely move.
  <span style="font-weight:600;">TIGAR</span>, which 3KR keeps, falls further than any
  canonical gene &mdash; the metabolic arm looks flat only because that fall is cancelled by
  <span style="font-weight:600;">GLS2</span> and <span style="font-weight:600;">SESN1</span> rising.
  The arm-level selectivity is not produced by the gene-level pattern the mechanism predicts.
</div>
</body></html>"""

Path("/home/claude/slide/pergene_slide.html").write_text(HTML)
print("ok")
