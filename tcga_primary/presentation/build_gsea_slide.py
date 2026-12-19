#!/usr/bin/env python3
"""Build the GSEA slide as a 1920x1080 HTML page matching the deck's style."""
from pathlib import Path

BG      = "#FAF7F2"
NAVY    = "#16335E"
INK     = "#2B3A4A"
ORANGE  = "#E8795C"
TEAL    = "#3A9B97"
GREY    = "#A3A29E"
GREYLN  = "#C9C6C0"
MUTE    = "#8C8B86"

# name, NES, q-label, colour-key, is_prespec
ROWS = [
    ("Interferon-\u03b3 response",            -2.47, "q &lt; 0.001", "down", False),
    ("Epithelial\u2013mesenchymal transition", -2.46, "q &lt; 0.001", "down", False),
    ("IL6 / JAK / STAT3 signalling",          -2.27, "q &lt; 0.001", "down", False),
    ("Hypoxia",                               -1.64, "q = 0.007", "down", False),
    ("MSigDB p53 pathway (200 genes)",        -1.44, "q = 0.035", "down", False),
    ("P53_METABOLIC_PRESPEC_INDUCED",         -1.33, "q = 0.080", "ns",   True),
    ("P53_CANONICAL_PRESPEC",                 -1.01, "q = 0.477", "ns",   True),
    ("MYC targets (V1)",                      +2.10, "q &lt; 0.001", "up",   False),
]
COL = {"down": ORANGE, "up": TEAL, "ns": GREY}

# plot geometry (px, 1920x1080 canvas)
PX0, PX1 = 760, 1620
DMIN, DMAX = -3.0, 2.5
SCALE = (PX1 - PX0) / (DMAX - DMIN)
def X(v): return PX0 + (v - DMIN) * SCALE
ZERO = X(0)

TOP, STEP, BARH = 382, 64, 21

bars, labels = [], []
for i, (name, nes, q, key, pre) in enumerate(ROWS):
    y = TOP + i * STEP
    c = COL[key]
    x0, x1 = (X(nes), ZERO) if nes < 0 else (ZERO, X(nes))
    outline = (f"background:{BG};border:2.5px solid {c};" if pre
               else f"background:{c};")
    bars.append(
        f'<div style="position:absolute;left:{x0:.1f}px;top:{y - BARH/2:.1f}px;'
        f'width:{x1-x0:.1f}px;height:{BARH}px;border-radius:5px;{outline}"></div>')
    weight = "600" if pre else "400"
    colr   = NAVY if pre else INK
    pill   = ('<span style="display:inline-block;margin-left:10px;font-size:15px;'
              f'font-weight:600;color:{MUTE};letter-spacing:.04em;">PRE-SPECIFIED</span>') if pre else ""
    fam    = ('font-family:\'Inter\',sans-serif;font-size:19px;letter-spacing:-.01em;'
              if pre else 'font-size:23px;')
    labels.append(
        f'<div style="position:absolute;right:{1920-PX0+28}px;top:{y-18:.1f}px;'
        f'text-align:right;{fam}font-weight:{weight};color:{colr};">{name}{pill}</div>')
    nes_txt = ("−" if nes < 0 else "+") + f"{abs(nes):.2f}"
    labels.append(
        f'<div style="position:absolute;left:1655px;top:{y-17:.1f}px;width:97px;'
        f'text-align:right;font-size:23px;font-weight:700;color:{NAVY};">'
        f'{nes_txt}</div>')
    labels.append(
        f'<div style="position:absolute;left:1772px;top:{y-15:.1f}px;'
        f'font-size:20px;color:{MUTE};">{q}</div>')

ticks = []
for t in [-3, -2, -1, 0, 1, 2]:
    ticks.append(
        f'<div style="position:absolute;left:{X(t):.1f}px;top:{TOP-52}px;width:1px;'
        f'height:{STEP*(len(ROWS)-1)+104}px;background:{GREYLN};opacity:.45;"></div>')
    ticks.append(
        f'<div style="position:absolute;left:{X(t)-40:.1f}px;top:{TOP+STEP*(len(ROWS)-1)+62}px;'
        f'width:80px;text-align:center;font-size:20px;color:{MUTE};">'
        f'{t if t>=0 else "−"+str(abs(t))}</div>')
zero_line = (f'<div style="position:absolute;left:{ZERO:.1f}px;top:{TOP-52}px;width:0;'
             f'height:{STEP*(len(ROWS)-1)+104}px;border-left:2px dashed {NAVY};opacity:.65;"></div>')

def pill(c, txt, filled=True):
    style = (f"background:{c};" if filled else f"background:{BG};border:2.5px solid {c};")
    return (f'<span style="display:inline-flex;align-items:center;margin-right:34px;">'
            f'<span style="width:46px;height:12px;border-radius:6px;{style}'
            f'display:inline-block;margin-right:12px;"></span>'
            f'<span style="font-size:20px;color:{INK};">{txt}</span></span>')

HTML = f"""<!DOCTYPE html><html><head><meta charset="utf-8"><style>
@page {{ size: 1920px 1080px; margin:0 }}
* {{ box-sizing:border-box; }}
body {{ margin:0; width:1920px; height:1080px; background:{BG};
  font-family:'Inter','Lato',sans-serif; color:{INK};
  -webkit-font-smoothing:antialiased; position:relative; overflow:hidden; }}
.blob {{ position:absolute; border-radius:50%; }}
h1 {{ font-family:'Montserrat','Inter',sans-serif; font-weight:800;
  font-size:66px; color:{NAVY}; margin:0; letter-spacing:-.025em; line-height:1.04; }}
</style></head><body>

<div class="blob" style="width:520px;height:420px;right:-90px;top:-130px;background:{ORANGE};opacity:.06;"></div>
<div class="blob" style="width:330px;height:300px;right:150px;top:120px;background:{TEAL};opacity:.05;"></div>
<div class="blob" style="width:560px;height:480px;right:-150px;bottom:-190px;background:#8FA8C4;opacity:.16;"></div>
<div class="blob" style="width:240px;height:220px;right:230px;bottom:-60px;background:{ORANGE};opacity:.07;"></div>

<div style="position:absolute;left:92px;top:72px;width:1080px;">
  <h1>The biggest difference between<br>these tumours isn\u2019t p53</h1>
  <div style="margin-top:22px;font-size:24px;color:{MUTE};line-height:1.45;">
    Hallmark GSEA, preranked &nbsp;·&nbsp; IDH-mutant vs IDH-wild-type,<br>
    TP53-wild-type gliomas, n&nbsp;=&nbsp;359 (183 IDH-mutant) &nbsp;·&nbsp; v7.0, 5000&nbsp;permutations, seed&nbsp;7
  </div>
</div>

<div style="position:absolute;left:94px;top:292px;">
  {pill(ORANGE, "Depleted in IDH-mutant")}
  {pill(TEAL, "Enriched in IDH-mutant")}
  {pill(GREY, "Our pre-specified p53 sets — not significant", filled=False)}
</div>

<div style="position:absolute;left:1655px;top:{TOP-92}px;width:97px;text-align:right;
  font-size:19px;color:{MUTE};letter-spacing:.03em;">NES</div>
<div style="position:absolute;left:1772px;top:{TOP-92}px;font-size:19px;color:{MUTE};
  font-style:italic;">q</div>

{''.join(ticks)}
{zero_line}
{''.join(bars)}
{''.join(labels)}



<div style="position:absolute;left:92px;bottom:48px;width:1700px;font-size:21px;
  line-height:1.5;color:{INK};">
  <span style="color:{NAVY};font-weight:700;">What this says.</span>
  Our pre-specified canonical p53 set is not distinguishable from a random gene set
  (q&nbsp;=&nbsp;0.48). MSigDB&rsquo;s broad 200-gene p53 pathway does shift down
  (q&nbsp;=&nbsp;0.035), but far less than the immune and stromal signatures that dominate
  the ranking &mdash; and those are the covariates in the
  &ldquo;+&nbsp;immune&nbsp;/&nbsp;EMT&nbsp;/&nbsp;inflammation&nbsp;/&nbsp;hypoxia&rdquo; row,
  which takes the selectivity effect to
  <span style="color:{NAVY};font-weight:700;">+0.01, p&nbsp;=&nbsp;0.94</span>.
</div>
</body></html>"""

out = Path("/home/claude/slide")
(out / "gsea_slide.html").write_text(HTML)
print("wrote", out / "gsea_slide.html")
