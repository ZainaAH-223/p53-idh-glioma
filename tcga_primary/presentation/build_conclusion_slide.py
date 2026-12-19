#!/usr/bin/env python3
"""Revised conclusion slide (replaces slide 9)."""
from pathlib import Path
from style import *

COLS = [
    (ORANGE, "The drop is real",
     "Canonical p53 target expression is substantially lower in IDH-mutant "
     "glioma, in TCGA and in GLASS.",
     "TCGA −0.69 unadjusted,  p = 6×10<sup>−38</sup>"),
    (TEAL, "The selectivity is not established",
     "Adjusting for immune, EMT, inflammation and hypoxia removes the contrast "
     "entirely. By GSEA our canonical set is indistinguishable from a random one, "
     "and gene by gene the 3KR pattern does not hold.",
     "contrast +0.01,  p = 0.94 &nbsp;·&nbsp; GSEA q = 0.48"),
    (AMBER, "The acetylation step is untested",
     "Only 6 IDH-mutant tumours had proteomic data, and 5 of those were "
     "TP53-mutant — the design's own exclusion. The mediation does not survive "
     "its own sensitivity check.",
     "indirect −0.33 → −0.09, CI crosses zero"),
]

cols = []
W, L0, GAPX = 520, 92, 50
for i, (c, head_, body, stat) in enumerate(COLS):
    x = L0 + i * (W + GAPX)
    cols.append(f"""
<div style="position:absolute;left:{x}px;top:292px;width:{W}px;">
  <div style="width:54px;height:7px;border-radius:4px;background:{c};margin-bottom:20px;"></div>
  <div style="font-size:28px;font-weight:700;color:{NAVY};line-height:1.25;
    letter-spacing:-.01em;margin-bottom:16px;">{head_}</div>
  <div style="font-size:21px;line-height:1.52;color:{INK};">{body}</div>
  <div style="margin-top:18px;font-size:20px;font-weight:600;color:{c};">{stat}</div>
</div>""")

HTML = head(h1=50) + f"""
<div style="position:absolute;left:92px;top:76px;width:1620px;">
  <h1>So, does IDH selectively weaken the canonical arm?</h1>
  <div style="margin-top:20px;font-size:44px;font-weight:800;color:{ORANGE};
    font-family:'Montserrat','Inter',sans-serif;letter-spacing:-.02em;">
    Not established.</div>
</div>

{''.join(cols)}

<div style="position:absolute;left:92px;top:648px;width:1736px;background:rgba(232,121,92,.07);
  border-left:6px solid {ORANGE};border-radius:6px;padding:24px 30px;">
  <div style="font-size:22px;line-height:1.5;color:{INK};">
    <span style="font-weight:700;color:{NAVY};">And the comparison is confounded by design.</span>
    164 of our 192 IDH-mutant TP53-wild-type tumours are oligodendroglioma, set against an
    IDH-wild-type group that is almost entirely glioblastoma. Restricting to TP53-wild-type
    removed nearly every astrocytoma, because IDH-mutant astrocytoma is nearly always
    TP53-mutant — so the IDH coefficient is partly measuring a difference between tumour types.
  </div>
</div>

<div style="position:absolute;left:92px;top:826px;width:1736px;">
  <div style="display:flex;gap:56px;">
    <div style="flex:1;">
      <div style="font-size:21px;font-weight:700;color:{TEAL};letter-spacing:.04em;
        margin-bottom:12px;">WHAT WE CAN SAY</div>
      <div style="font-size:23px;line-height:1.5;color:{INK};">
        Canonical p53 target expression is markedly and reproducibly lower in
        IDH-mutant glioma.</div>
    </div>
    <div style="flex:1;">
      <div style="font-size:21px;font-weight:700;color:{ORANGE};letter-spacing:.04em;
        margin-bottom:12px;">WHAT WE CANNOT SAY</div>
      <div style="font-size:23px;line-height:1.5;color:{INK};">
        That the drop is selective, that it runs through acetylation, or that it
        reflects p53 rather than which cells are in the tissue.</div>
    </div>
  </div>
</div>

<div style="position:absolute;left:92px;bottom:40px;font-size:18px;color:{MUTE};font-style:italic;">
  Gene sets locked before analysis · contract hash 51d6d7c4d5b6 · all sensitivity
  analyses reported, including those that remove the effect
</div>
</body></html>"""

Path("/home/claude/slide/conclusion_slide.html").write_text(HTML)
print("ok")
