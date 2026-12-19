// Three replacement/addition slides for the IDH-p53 glioma deck.
// Canvas reasoning: design was laid out on 1920x1080 px. LAYOUT_WIDE is
// 13.333in x 7.5in, so 1 px = 1/144 in and 1 px = 0.5 pt exactly.
const pptxgen = require("pptxgenjs");
const IN = (px) => px / 144;
const PT = (px) => px / 2;

const THEME = {
  name: "IDH p53 Glioma",
  headFontFace: "Calibri",
  bodyFontFace: "Calibri",
  colors: {
    dk1: "16335E", lt1: "FAF7F2", dk2: "2B3A4A", lt2: "FFFFFF",
    accent1: "E8795C", accent2: "3A9B97", accent3: "DEA74C",
    accent4: "A3A29E", accent5: "8C8B86", accent6: "C9C6C0",
    hlink: "3A9B97", folHlink: "8C8B86",
  },
};
const BG = "FAF7F2", NAVY = "16335E", INK = "2B3A4A", ORANGE = "E8795C",
      TEAL = "3A9B97", AMBER = "DEA74C", GREY = "A3A29E", GREYLN = "C9C6C0",
      MUTE = "8C8B86";

const pres = new pptxgen();
pres.layout = "LAYOUT_WIDE";
pres.theme = { headFontFace: THEME.headFontFace, bodyFontFace: THEME.bodyFontFace };
pres.author = "Zaina Alhemeiri & Asma Khalil";
pres.title = "IDH / p53 glioma project - added slides";

const S = pres.ShapeType;

// ---------------------------------------------------------------- helpers
function decor(slide) {
  // soft background blobs, echoing the existing deck
  const blobs = [
    { x: 1740, y: -130, w: 520, h: 420, c: ORANGE, t: 94 },
    { x: 1440, y: 120, w: 330, h: 300, c: TEAL, t: 95 },
    { x: 1510, y: 790, w: 560, h: 480, c: "8FA8C4", t: 84 },
    { x: 1450, y: 1020, w: 240, h: 220, c: ORANGE, t: 93 },
  ];
  blobs.forEach((b, i) => slide.addShape(S.ellipse, {
    x: IN(b.x), y: IN(b.y), w: IN(b.w), h: IN(b.h),
    fill: { color: b.c, transparency: b.t }, line: { type: "none" },
    objectName: `blob${i + 1}`,
  }));
}
function tx(slide, text, o) {
  slide.addText(text, Object.assign({ isTextBox: true, margin: 0, valign: "top" }, o));
}
function title(slide, text, px = 70, w = 1180, y = 66) {
  tx(slide, text, {
    x: IN(92), y: IN(y), w: IN(w), h: IN(px * 2.3),
    fontSize: PT(px), bold: true, color: NAVY, fontFace: "Calibri",
    lineSpacingMultiple: 1.05, charSpacing: -0.6, valign: "top",
    objectName: "title",
  });
}
function legendPill(slide, x, y, colour, label, filled = true, fs = 21) {
  slide.addShape(S.roundRect, {
    x: IN(x), y: IN(y), w: IN(46), h: IN(13), rectRadius: 0.045,
    fill: filled ? { color: colour } : { color: BG },
    line: filled ? { type: "none" } : { color: colour, width: 1.75 },
  });
  tx(slide, label, { x: IN(x + 60), y: IN(y - 9), w: IN(620), h: IN(32),
    fontSize: PT(fs), color: INK, valign: "middle" });
}

// ============================================================== SLIDE 1
// GSEA hallmark result
function slideGsea() {
  const sl = pres.addSlide({ sectionTitle: "Added slides" });
  sl.background = { color: BG };
  decor(sl);

  title(sl, "The biggest difference between\nthese tumours isn't p53", 70, 1200, 62);
  tx(sl, "Hallmark GSEA, preranked  ·  IDH-mutant vs IDH-wild-type,\n" +
         "TP53-wild-type gliomas, n = 359 (183 IDH-mutant)  ·  v7.0, 5000 permutations, seed 7", {
    x: IN(92), y: IN(240), w: IN(1180), h: IN(84),
    fontSize: PT(24), color: MUTE, lineSpacingMultiple: 1.35 });

  legendPill(sl, 94, 332, ORANGE, "Depleted in IDH-mutant");
  legendPill(sl, 560, 332, TEAL, "Enriched in IDH-mutant");
  legendPill(sl, 1020, 332, GREY, "Our pre-specified p53 sets — not significant", false);

  const rows = [
    ["Interferon-γ response", -2.47, "q < 0.001", ORANGE, false],
    ["Epithelial–mesenchymal transition", -2.46, "q < 0.001", ORANGE, false],
    ["IL6 / JAK / STAT3 signalling", -2.27, "q < 0.001", ORANGE, false],
    ["Hypoxia", -1.64, "q = 0.007", ORANGE, false],
    ["MSigDB p53 pathway (200 genes)", -1.44, "q = 0.035", ORANGE, false],
    ["P53_METABOLIC_PRESPEC_INDUCED", -1.33, "q = 0.080", GREY, true],
    ["P53_CANONICAL_PRESPEC", -1.01, "q = 0.477", GREY, true],
    ["MYC targets (V1)", 2.10, "q < 0.001", TEAL, false],
  ];
  const PX0 = 800, PX1 = 1560, DMIN = -3.0, DMAX = 2.5;
  const SC = (PX1 - PX0) / (DMAX - DMIN), X = (v) => PX0 + (v - DMIN) * SC;
  const ZERO = X(0), TOP = 436, STEP = 62, BARH = 22;
  const BOT = TOP + STEP * (rows.length - 1);

  [-3, -2, -1, 0, 1, 2].forEach((t) => {
    sl.addShape(S.line, { x: IN(X(t)), y: IN(TOP - 48), w: 0, h: IN(BOT - TOP + 96),
      line: { color: GREYLN, width: 0.75 } });
    tx(sl, (t < 0 ? "−" : "") + Math.abs(t), { x: IN(X(t) - 40), y: IN(BOT + 50),
      w: IN(80), h: IN(30), fontSize: PT(20), color: MUTE, align: "center" });
  });
  sl.addShape(S.line, { x: IN(ZERO), y: IN(TOP - 48), w: 0, h: IN(BOT - TOP + 96),
    line: { color: NAVY, width: 1.5, dashType: "dash" } });

  tx(sl, "NES", { x: IN(1600), y: IN(TOP - 86), w: IN(104), h: IN(28),
    fontSize: PT(19), color: MUTE, align: "right" });
  tx(sl, "q", { x: IN(1724), y: IN(TOP - 86), w: IN(80), h: IN(28),
    fontSize: PT(19), color: MUTE, italic: true });

  rows.forEach(([name, nes, q, col, pre], i) => {
    const y = TOP + i * STEP;
    const x0 = nes < 0 ? X(nes) : ZERO, w = Math.abs(X(nes) - ZERO);
    sl.addShape(S.roundRect, {
      x: IN(x0), y: IN(y - BARH / 2), w: IN(Math.max(w, 6)), h: IN(BARH),
      rectRadius: 0.05,
      fill: pre ? { color: BG } : { color: col },
      line: pre ? { color: col, width: 1.75 } : { type: "none" },
      objectName: `bar_${name.slice(0, 14)}`,
    });
    tx(sl, name, { x: IN(200), y: IN(y - 20), w: IN(570), h: IN(40),
      fontSize: PT(pre ? 20 : 23), bold: pre, color: pre ? NAVY : INK,
      align: "right", valign: "middle" });
    if (pre) tx(sl, "PRE-SPECIFIED", { x: IN(200), y: IN(y + 8), w: IN(570), h: IN(24),
      fontSize: PT(15), bold: true, color: MUTE, align: "right", charSpacing: 0.5 });
    tx(sl, (nes < 0 ? "−" : "+") + Math.abs(nes).toFixed(2),
      { x: IN(1600), y: IN(y - 18), w: IN(104), h: IN(36), fontSize: PT(23),
        bold: true, color: NAVY, align: "right", valign: "middle" });
    tx(sl, q, { x: IN(1724), y: IN(y - 16), w: IN(140), h: IN(32),
      fontSize: PT(20), color: MUTE, valign: "middle" });
  });

  tx(sl, [
    { text: "What this says. ", options: { bold: true, color: NAVY } },
    { text: "Our pre-specified canonical p53 set is not distinguishable from a random gene " +
            "set (q = 0.48). MSigDB's broad 200-gene p53 pathway does shift down (q = 0.035), " +
            "but far less than the immune and stromal signatures that dominate the ranking — " +
            "and those are the covariates in the “+ immune / EMT / inflammation / hypoxia” " +
            "row, which takes the selectivity effect to " },
    { text: "+0.01, p = 0.94", options: { bold: true, color: NAVY } },
    { text: "." },
  ], { x: IN(92), y: IN(950), w: IN(1740), h: IN(104), fontSize: PT(21),
       color: INK, lineSpacingMultiple: 1.42, objectName: "takeaway" });

  sl.addNotes("GSEA ranks all ~17,000 genes by the IDH-mutant vs IDH-wild-type difference, " +
    "then asks whether each of 50 standard hallmark gene sets piles up at one end. " +
    "NES is the strength and direction of that pile-up; q is the false-discovery rate across " +
    "the 50 sets. Our own canonical set behaves like a random set of six genes. " +
    "The dominant axis separating these tumours is immune and stromal, which is why " +
    "adjusting for those four programmes removes the selectivity effect.");
}

// ============================================================== SLIDE 2
// Per-gene forest
function slidePerGene() {
  const sl = pres.addSlide({ sectionTitle: "Added slides" });
  sl.background = { color: BG };
  decor(sl);

  title(sl, "Inside the arms, the genes don't\nfollow the 3KR model", 62, 1160, 62);
  tx(sl, "Unadjusted IDH-mutant minus IDH-wild-type difference, one gene at a time.\n" +
         "TCGA, TP53-wild-type, n = 370. Expression in z units, no signs applied;\n" +
         "bars left of zero are lower in IDH-mutant tumours.", {
    x: IN(92), y: IN(224), w: IN(1180), h: IN(120),
    fontSize: PT(23), color: MUTE, lineSpacingMultiple: 1.35 });

  const GROUPS = [
    ["CANONICAL ARM", "3KR loses these targets", ORANGE, [
      ["GADD45A", -1.457, "p = 9e−74", null],
      ["BAX", -1.433, "p = 2e−56", null],
      ["MDM2", -0.760, "p = 1e−10", null],
      ["BBC3 / PUMA", -0.327, "p = 0.001", null],
      ["CDKN1A / p21", -0.199, "p = 0.019", "barely moves"],
      ["PMAIP1 / NOXA", 0.014, "p = 0.89", "does not move"],
    ]],
    ["METABOLIC ARM", "3KR keeps these targets", TEAL, [
      ["TIGAR", -1.372, "p = 1e−72", "falls hardest of all 11"],
      ["SESN2", -0.491, "p = 4e−06", null],
      ["SLC7A11", -0.066, "p = 0.56", "no raw difference"],
      ["SESN1", 0.468, "p = 1e−06", null],
      ["GLS2", 0.746, "p = 2e−14", null],
    ]],
  ];
  const PX0 = 840, PX1 = 1540, DMIN = -1.6, DMAX = 1.0;
  const SC = (PX1 - PX0) / (DMAX - DMIN), X = (v) => PX0 + (v - DMIN) * SC;
  const ZERO = X(0), BARH = 19;
  let y = 352, STEP = 40, GAP = 42;
  const items = [];
  GROUPS.forEach(([gname, gsub, gcol, genes]) => {
    items.push(["hdr", y, gname, gsub, gcol]); y += GAP;
    genes.forEach((g) => { items.push(["bar", y, g, gcol]); y += STEP; });
    y += 14;
  });
  const TOPG = 318, BOTG = y - STEP - 14 + 26;

  [-1.5, -1.0, -0.5, 0, 0.5, 1.0].forEach((t) => {
    sl.addShape(S.line, { x: IN(X(t)), y: IN(TOPG), w: 0, h: IN(BOTG - TOPG),
      line: { color: GREYLN, width: 0.75 } });
    tx(sl, (t < 0 ? "−" : "") + Math.abs(t).toFixed(1), { x: IN(X(t) - 40), y: IN(BOTG + 14),
      w: IN(80), h: IN(30), fontSize: PT(19), color: MUTE, align: "center" });
  });
  sl.addShape(S.line, { x: IN(ZERO), y: IN(TOPG), w: 0, h: IN(BOTG - TOPG),
    line: { color: NAVY, width: 1.5, dashType: "dash" } });

  tx(sl, "EFFECT", { x: IN(1570), y: IN(282), w: IN(104), h: IN(28),
    fontSize: PT(18), color: MUTE, align: "right", charSpacing: 0.4 });

  items.forEach((it) => {
    if (it[0] === "hdr") {
      const [, yy, gname, gsub, gcol] = it;
      tx(sl, gname, { x: IN(200), y: IN(yy - 28), w: IN(600), h: IN(34),
        fontSize: PT(20), bold: true, color: gcol, align: "right",
        valign: "middle", charSpacing: 0.7 });
      tx(sl, gsub, { x: IN(PX0 + 10), y: IN(yy - 28), w: IN(500), h: IN(34),
        fontSize: PT(18), italic: true, color: MUTE, valign: "middle" });
      return;
    }
    const [, yy, g, col] = it;
    const [gene, beta, plab, note] = g;
    const x0 = beta < 0 ? X(beta) : ZERO, w = Math.abs(X(beta) - ZERO);
    sl.addShape(S.roundRect, {
      x: IN(x0), y: IN(yy - BARH / 2), w: IN(Math.max(w, 6)), h: IN(BARH),
      rectRadius: 0.045, fill: { color: col }, line: { type: "none" },
      objectName: `gene_${gene.split(" ")[0]}`,
    });
    tx(sl, gene, { x: IN(260), y: IN(yy - 19), w: IN(540), h: IN(38),
      fontSize: PT(22), color: INK, align: "right", valign: "middle" });
    tx(sl, (beta < 0 ? "−" : "+") + Math.abs(beta).toFixed(2),
      { x: IN(1570), y: IN(yy - 19), w: IN(104), h: IN(38), fontSize: PT(22),
        bold: true, color: NAVY, align: "right", valign: "middle" });
    tx(sl, plab, { x: IN(1692), y: IN(yy - 17), w: IN(150), h: IN(34),
      fontSize: PT(18), color: MUTE, valign: "middle" });
    if (note) {
      const rightSide = beta >= 0 || gene === "TIGAR";
      tx(sl, note, rightSide
        ? { x: IN(Math.max(x0 + w, ZERO) + 14), y: IN(yy - 17), w: IN(330), h: IN(34),
            fontSize: PT(17), italic: true, color: MUTE, valign: "middle" }
        : { x: IN(x0 - 344), y: IN(yy - 17), w: IN(330), h: IN(34),
            fontSize: PT(17), italic: true, color: MUTE, align: "right", valign: "middle" });
    }
  });

  tx(sl, [
    { text: "What this says. ", options: { bold: true, color: NAVY } },
    { text: "At arm level the prediction holds: canonical averages " },
    { text: "−0.69", options: { bold: true } },
    { text: " against metabolic " },
    { text: "−0.14", options: { bold: true } },
    { text: ". At gene level it does not. CDKN1A and NOXA, the two targets 3KR most clearly " +
            "loses, barely move. TIGAR, which 3KR keeps, falls further than any canonical gene — " +
            "the metabolic arm looks flat only because that fall is cancelled by GLS2 and SESN1 " +
            "rising. The arm-level selectivity is not produced by the gene-level pattern the " +
            "mechanism predicts." },
  ], { x: IN(92), y: IN(946), w: IN(1740), h: IN(108), fontSize: PT(21),
       color: INK, lineSpacingMultiple: 1.4, objectName: "takeaway" });

  sl.addNotes("The 3KR mouse predicts which genes should fall: the ones acetylation-dead p53 " +
    "loses (CDKN1A, PUMA, NOXA) and not the ones it keeps (TIGAR, MDM2). " +
    "The arm averages match the prediction, but the genes inside them do not. " +
    "CDKN1A moves −0.20 and NOXA +0.01, while TIGAR falls −1.37. The metabolic arm " +
    "only looks flat because TIGAR's fall is cancelled by GLS2 and SESN1 going up.");
}

// ============================================================== SLIDE 3
// Revised conclusion
function slideConclusion() {
  const sl = pres.addSlide({ sectionTitle: "Added slides" });
  sl.background = { color: BG };
  decor(sl);

  title(sl, "So, does IDH selectively weaken the canonical arm?", 64, 1640, 72);
  tx(sl, "Not established.", { x: IN(92), y: IN(196), w: IN(900), h: IN(80),
    fontSize: PT(56), bold: true, color: ORANGE, charSpacing: -0.6 });

  const COLS = [
    [ORANGE, "The drop is real",
     "Canonical p53 target expression is substantially lower in IDH-mutant glioma, " +
     "in TCGA and in GLASS.",
     "TCGA −0.69 unadjusted · p = 6×10⁻³⁸"],
    [TEAL, "The selectivity is not established",
     "Adjusting for immune, EMT, inflammation and hypoxia removes the contrast entirely. " +
     "By GSEA our canonical set is indistinguishable from a random one, and gene by gene " +
     "the 3KR pattern does not hold.",
     "contrast +0.01, p = 0.94  ·  GSEA q = 0.48"],
    [AMBER, "The acetylation step is untested",
     "Only 6 IDH-mutant tumours had proteomic data, and 5 of those were TP53-mutant — " +
     "the design's own exclusion. The mediation does not survive its own sensitivity check.",
     "indirect −0.33 → −0.09, CI crosses zero"],
  ];
  const W = 520, L0 = 92, GAPX = 50, CTOP = 300;
  COLS.forEach(([c, head, body, stat], i) => {
    const x = L0 + i * (W + GAPX);
    sl.addShape(S.roundRect, { x: IN(x), y: IN(CTOP), w: IN(54), h: IN(8),
      rectRadius: 0.03, fill: { color: c }, line: { type: "none" } });
    tx(sl, head, { x: IN(x), y: IN(CTOP + 30), w: IN(W), h: IN(76),
      fontSize: PT(29), bold: true, color: NAVY, lineSpacingMultiple: 1.2 });
    tx(sl, body, { x: IN(x), y: IN(CTOP + 118), w: IN(W), h: IN(190),
      fontSize: PT(21), color: INK, lineSpacingMultiple: 1.45 });
    tx(sl, stat, { x: IN(x), y: IN(CTOP + 318), w: IN(W), h: IN(40),
      fontSize: PT(20), bold: true, color: c });
  });

  sl.addShape(S.roundRect, { x: IN(92), y: IN(676), w: IN(1740), h: IN(150),
    rectRadius: 0.05, fill: { color: ORANGE, transparency: 93 }, line: { type: "none" },
    objectName: "confound_panel" });
  tx(sl, [
    { text: "And the comparison is confounded by design. ", options: { bold: true, color: NAVY } },
    { text: "164 of our 192 IDH-mutant TP53-wild-type tumours are oligodendroglioma, set " +
            "against an IDH-wild-type group that is almost entirely glioblastoma. Restricting " +
            "to TP53-wild-type removed nearly every astrocytoma, because IDH-mutant astrocytoma " +
            "is nearly always TP53-mutant — so the IDH coefficient is partly measuring a " +
            "difference between tumour types." },
  ], { x: IN(126), y: IN(700), w: IN(1672), h: IN(104), fontSize: PT(22),
       color: INK, lineSpacingMultiple: 1.4 });

  tx(sl, "WHAT WE CAN SAY", { x: IN(92), y: IN(862), w: IN(820), h: IN(32),
    fontSize: PT(21), bold: true, color: TEAL, charSpacing: 0.6 });
  tx(sl, "Canonical p53 target expression is markedly and reproducibly lower in IDH-mutant glioma.",
    { x: IN(92), y: IN(904), w: IN(820), h: IN(90), fontSize: PT(23), color: INK,
      lineSpacingMultiple: 1.4 });
  tx(sl, "WHAT WE CANNOT SAY", { x: IN(1012), y: IN(862), w: IN(820), h: IN(32),
    fontSize: PT(21), bold: true, color: ORANGE, charSpacing: 0.6 });
  tx(sl, "That the drop is selective, that it runs through acetylation, or that it reflects " +
         "p53 rather than which cells are in the tissue.",
    { x: IN(1012), y: IN(904), w: IN(820), h: IN(90), fontSize: PT(23), color: INK,
      lineSpacingMultiple: 1.4 });

  tx(sl, "Gene sets locked before analysis · contract hash 51d6d7c4d5b6 · all sensitivity " +
         "analyses reported, including those that remove the effect",
    { x: IN(92), y: IN(1012), w: IN(1740), h: IN(30), fontSize: PT(18),
      italic: true, color: MUTE });

  sl.addNotes("Three claims, one survives. The drop is real and reproducible. " +
    "The selectivity is not established: it disappears under composition adjustment, " +
    "GSEA cannot distinguish our canonical set from a random one, and the gene-level " +
    "pattern contradicts the mechanism. The acetylation step could not be tested at n = 6. " +
    "And the IDH-mutant TP53-wild-type group is 85% oligodendroglioma, so the comparison " +
    "is partly between tumour types rather than between IDH states.");
}

pres.addSection({ title: "Added slides" });
slideGsea();
slidePerGene();
slideConclusion();

(async () => {
  await pres.writeFile({ fileName: "/home/claude/slide/idh_p53_added_slides.pptx" });
  const { applyTheme } = require("/root/.claude/skills/synced/4e482337-6843-493c-b96d-d507947518e2_d315e9fd-581b-406c-9727-ddb02268dd2a/pptx/scripts/apply_theme.js");
  await applyTheme("/home/claude/slide/idh_p53_added_slides.pptx", THEME);
  console.log("written");
})();
