// Reworked background / motivation slides, clinically framed.
const pptxgen = require("pptxgenjs");
const IN = (px) => px / 144;
const PT = (px) => px / 2;

const THEME = {
  name: "IDH p53 Glioma",
  headFontFace: "Calibri", bodyFontFace: "Calibri",
  colors: {
    dk1: "16335E", lt1: "FAF7F2", dk2: "2B3A4A", lt2: "FFFFFF",
    accent1: "E8795C", accent2: "3A9B97", accent3: "DEA74C",
    accent4: "A3A29E", accent5: "8C8B86", accent6: "C9C6C0",
    hlink: "3A9B97", folHlink: "8C8B86",
  },
};
const BG = "FAF7F2", NAVY = "16335E", INK = "2B3A4A", ORANGE = "E8795C",
      TEAL = "3A9B97", AMBER = "DEA74C", MUTE = "8C8B86", GREYLN = "C9C6C0";

const pres = new pptxgen();
pres.layout = "LAYOUT_WIDE";
pres.theme = { headFontFace: THEME.headFontFace, bodyFontFace: THEME.bodyFontFace };
pres.author = "Zaina Alhemeiri & Asma Khalil";
pres.title = "IDH / p53 glioma project - background";
const S = pres.ShapeType;

function decor(sl) {
  [[1740,-130,520,420,ORANGE,94],[1440,120,330,300,TEAL,95],
   [1510,790,560,480,"8FA8C4",84],[1450,1020,240,220,ORANGE,93]]
  .forEach(([x,y,w,h,c,t],i)=>sl.addShape(S.ellipse,{
    x:IN(x),y:IN(y),w:IN(w),h:IN(h),
    fill:{color:c,transparency:t},line:{type:"none"},objectName:`blob${i+1}`}));
}
function tx(sl, text, o) {
  sl.addText(text, Object.assign({ isTextBox: true, margin: 0, valign: "top" }, o));
}
function title(sl, text, px = 64, w = 1500, y = 66) {
  tx(sl, text, { x: IN(92), y: IN(y), w: IN(w), h: IN(px * 2.4),
    fontSize: PT(px), bold: true, color: NAVY, lineSpacingMultiple: 1.06,
    charSpacing: -0.6, objectName: "title" });
}
function card(sl, x, y, w, h, tint) {
  sl.addShape(S.roundRect, { x: IN(x), y: IN(y), w: IN(w), h: IN(h),
    rectRadius: 0.06, fill: { color: tint, transparency: 93 }, line: { type: "none" } });
}

// ===================================================== 1. the clinical decision
function s1() {
  const sl = pres.addSlide({ sectionTitle: "Background" });
  sl.background = { color: BG }; decor(sl);
  title(sl, "A decision no one can make on biology yet", 62, 1500, 68);
  tx(sl, "A grade 2 IDH-mutant glioma, resected. The patient is 34. Three options are on the table, " +
         "and all three are defensible.", {
    x: IN(92), y: IN(168), w: IN(1480), h: IN(60), fontSize: PT(25),
    color: MUTE, lineSpacingMultiple: 1.35 });

  const CARDS = [
    [TEAL, "Watch and wait", "Nothing now, scan every few months.",
     "No toxicity, but the tumour is still there. Median progression-free survival is about 4 years in IDH-mutant astrocytoma."],
    [AMBER, "Vorasidenib", "Oral IDH inhibitor, approved August 2024.",
     "Doubles progression-free survival to 27.7 months and pushes back the need for radiation or chemotherapy — median time to next treatment not yet reached, against 17.8 months on placebo."],
    [ORANGE, "Radiation ± temozolomide", "The established genotoxic therapy.",
     "The longest control of the three — about 6.2 years progression-free and 14.4 years overall — but radiation costs cognition over the decades this patient is expected to live."],
  ];
  const W = 560, L0 = 92, GX = 32, TOP = 262, H = 400;
  CARDS.forEach(([c, name, sub, body], i) => {
    const x = L0 + i * (W + GX);
    card(sl, x, TOP, W, H, c);
    sl.addShape(S.roundRect, { x: IN(x + 34), y: IN(TOP + 34), w: IN(50), h: IN(9),
      rectRadius: 0.03, fill: { color: c }, line: { type: "none" } });
    tx(sl, name, { x: IN(x + 34), y: IN(TOP + 62), w: IN(W - 68), h: IN(44),
      fontSize: PT(30), bold: true, color: NAVY });
    tx(sl, sub, { x: IN(x + 34), y: IN(TOP + 112), w: IN(W - 68), h: IN(36),
      fontSize: PT(21), italic: true, color: c });
    tx(sl, body, { x: IN(x + 34), y: IN(TOP + 158), w: IN(W - 68), h: IN(216),
      fontSize: PT(22), color: INK, lineSpacingMultiple: 1.45 });
  });

  card(sl, 92, 712, 1740, 190, NAVY);
  tx(sl, [
    { text: "The gap. ", options: { bold: true, color: NAVY } },
    { text: "Which option a patient is offered still turns on grade, residual tumour volume and age. " +
            "It does not turn on anything measured in the tumour about how it will respond. " +
            "Practice varies substantially between institutions precisely because the biology " +
            "that would settle it has not been identified." },
  ], { x: IN(128), y: IN(744), w: IN(1672), h: IN(130), fontSize: PT(24),
       color: INK, lineSpacingMultiple: 1.5 });

  tx(sl, "Numbers come from separate cohorts (INDIGO for vorasidenib; a 183-patient IDH-mutant " +
         "astrocytoma series for the others) and are not a head-to-head comparison.",
    { x: IN(92), y: IN(1008), w: IN(1740), h: IN(34), fontSize: PT(18),
      italic: true, color: MUTE });
  sl.addNotes("Set the scene with a real decision. All three options are defensible, which is why " +
    "practice varies. Nothing currently measured in the tumour tells you which lever to pull. " +
    "Stress that the numbers are from different cohorts.");
}

// ===================================================== 2. why p53
function s2() {
  const sl = pres.addSlide({ sectionTitle: "Background" });
  sl.background = { color: BG }; decor(sl);
  title(sl, "Two of those three options work through p53", 62, 1500, 68);
  tx(sl, "Radiation and temozolomide do not kill cells directly. They break DNA, and the cell " +
         "then decides what to do about it.", {
    x: IN(92), y: IN(168), w: IN(1480), h: IN(60), fontSize: PT(25),
    color: MUTE, lineSpacingMultiple: 1.35 });

  const STEPS = [
    ["Radiation\n+ temozolomide", ORANGE], ["DNA damage", ORANGE],
    ["p53 switches on", NAVY], ["Arrest, apoptosis,\nsenescence", TEAL],
  ];
  const BW = 336, GAP = 96, TOP = 290, BH = 150;
  STEPS.forEach(([label, c], i) => {
    const x = 92 + i * (BW + GAP);
    card(sl, x, TOP, BW, BH, c);
    tx(sl, label, { x: IN(x + 24), y: IN(TOP + 20), w: IN(BW - 48), h: IN(BH - 40),
      fontSize: PT(26), bold: true, color: c === NAVY ? NAVY : INK,
      align: "center", valign: "middle", lineSpacingMultiple: 1.25 });
    if (i < 3) tx(sl, "→", { x: IN(x + BW + 10), y: IN(TOP + 46), w: IN(76), h: IN(60),
      fontSize: PT(44), color: MUTE, align: "center" });
  });

  tx(sl, [
    { text: "So the amount of canonical p53 output a tumour has left should predict how much it " +
            "gains from genotoxic therapy. " },
    { text: "A tumour whose damage-response arm is already muted has less to gain from being damaged.",
      options: { bold: true, color: NAVY } },
  ], { x: IN(92), y: IN(500), w: IN(1740), h: IN(84), fontSize: PT(25),
       color: INK, lineSpacingMultiple: 1.45 });

  card(sl, 92, 624, 1740, 182, NAVY);
  tx(sl, "The part that makes this testable", { x: IN(128), y: IN(656), w: IN(1670), h: IN(36),
    fontSize: PT(22), bold: true, color: TEAL, charSpacing: 0.5 });
  tx(sl, "Every tumour in this project is TP53-wild-type. The gene itself is intact and the protein " +
         "is normal, so any difference we see is a difference in p53 output, not in p53 sequence. " +
         "That is what lets us ask whether something outside the gene is turning the response down.",
    { x: IN(128), y: IN(700), w: IN(1670), h: IN(96), fontSize: PT(23),
      color: INK, lineSpacingMultiple: 1.45 });

  tx(sl, "p53 is mutated in about half of all human cancers — but not in these. " +
         "In IDH-mutant glioma the interesting question is not whether p53 is broken, " +
         "but whether it is being listened to.",
    { x: IN(92), y: IN(892), w: IN(1740), h: IN(84), fontSize: PT(23),
      color: INK, lineSpacingMultiple: 1.45 });
  sl.addNotes("The link from therapy to p53 is the reason this project is clinically relevant at all. " +
    "RT and TMZ work by damaging DNA; p53 is what converts damage into death or arrest. " +
    "And because we restrict to TP53-wild-type tumours, any difference is in output, not sequence.");
}

// ===================================================== 3. two arms
function s3() {
  const sl = pres.addSlide({ sectionTitle: "Background" });
  sl.background = { color: BG }; decor(sl);
  title(sl, "But p53 is not one dial — it has two arms\nthat can fail separately", 60, 1420, 62);
  tx(sl, "Li et al., Cell 2012 made a mouse whose p53 cannot be acetylated on three lysines (3KR). " +
         "The two halves of its programme came apart.", {
    x: IN(92), y: IN(232), w: IN(1480), h: IN(60), fontSize: PT(24),
    color: MUTE, lineSpacingMultiple: 1.35 });

  const ARMS = [
    [ORANGE, "Canonical arm", "LOST in the 3KR mouse",
     "CDKN1A / p21 · BBC3 / PUMA · PMAIP1 / NOXA\nBAX · GADD45A · MDM2",
     "Cell-cycle arrest, apoptosis, senescence — the damage response that " +
     "radiation and temozolomide rely on.",
     "If this arm is down, genotoxic therapy has less to work with."],
    [TEAL, "Metabolic arm", "KEPT in the 3KR mouse",
     "TIGAR · GLS2 · SESN1 · SESN2\nSLC7A11 (repressed)",
     "Redox and metabolic control. Jiang et al., Nature 2015 showed the 3KR mouse still " +
     "suppresses tumours — through ferroptosis, by repressing SLC7A11.",
     "If this arm is intact, ferroptosis remains an available vulnerability."],
  ];
  const W = 854, L0 = 92, GX = 44, TOP = 312, H = 470;
  ARMS.forEach(([c, name, verdict, genes, what, implication], i) => {
    const x = L0 + i * (W + GX);
    card(sl, x, TOP, W, H, c);
    tx(sl, name, { x: IN(x + 36), y: IN(TOP + 32), w: IN(W - 72), h: IN(44),
      fontSize: PT(31), bold: true, color: NAVY });
    tx(sl, verdict, { x: IN(x + 36), y: IN(TOP + 82), w: IN(W - 72), h: IN(34),
      fontSize: PT(21), bold: true, color: c, charSpacing: 0.6 });
    tx(sl, genes, { x: IN(x + 36), y: IN(TOP + 126), w: IN(W - 72), h: IN(76),
      fontSize: PT(22), bold: true, color: INK, lineSpacingMultiple: 1.35 });
    sl.addShape(S.line, { x: IN(x + 36), y: IN(TOP + 216), w: IN(W - 72), h: 0,
      line: { color: GREYLN, width: 1 } });
    tx(sl, what, { x: IN(x + 36), y: IN(TOP + 238), w: IN(W - 72), h: IN(118),
      fontSize: PT(22), color: INK, lineSpacingMultiple: 1.45 });
    tx(sl, implication, { x: IN(x + 36), y: IN(TOP + 384), w: IN(W - 72), h: IN(66),
      fontSize: PT(22), bold: true, color: c, lineSpacingMultiple: 1.4 });
  });

  tx(sl, "The two arms point at different drugs. That is what makes knowing which one a tumour " +
         "has kept worth measuring.",
    { x: IN(92), y: IN(822), w: IN(1740), h: IN(50), fontSize: PT(25),
      color: NAVY, bold: true });
  tx(sl, "Li T. et al., Cell 2012;149:1269–83 (p53 3KR mouse)  ·  " +
         "Jiang L. et al., Nature 2015;520:57–62 (ferroptosis, SLC7A11)",
    { x: IN(92), y: IN(1012), w: IN(1740), h: IN(32), fontSize: PT(18),
      italic: true, color: MUTE });
  sl.addNotes("This is the conceptual core. p53 function is usually spoken of as one thing. " +
    "The 3KR mouse shows it is at least two things that can be separated. " +
    "The canonical arm is the one genotoxic therapy depends on; the metabolic arm points to " +
    "ferroptosis instead. Which arm survives in a given tumour is therefore a drug-allocation question.");
}

// ===================================================== 4. hypothesis + so what
function s4() {
  const sl = pres.addSlide({ sectionTitle: "Background" });
  sl.background = { color: BG }; decor(sl);
  title(sl, "Our question: does IDH mutation take down one arm and not the other?", 54, 1620, 62);

  const CHAIN = ["IDH1 / IDH2\nmutation", "2-hydroxyglutarate\naccumulates",
                 "α-KG-dependent\ndemethylases inhibited", "Genome-wide\nmethylation (G-CIMP)"];
  const BW = 372, GAP = 46, TOP = 192, BH = 112;
  CHAIN.forEach((label, i) => {
    const x = 92 + i * (BW + GAP);
    card(sl, x, TOP, BW, BH, NAVY);
    tx(sl, label, { x: IN(x + 18), y: IN(TOP + 16), w: IN(BW - 36), h: IN(BH - 32),
      fontSize: PT(21), bold: true, color: NAVY, align: "center",
      valign: "middle", lineSpacingMultiple: 1.25 });
    if (i < 3) tx(sl, "→", { x: IN(x + BW + 2), y: IN(TOP + 30), w: IN(42), h: IN(52),
      fontSize: PT(32), color: MUTE, align: "center" });
  });

  card(sl, 92, 338, 1740, 136, ORANGE);
  tx(sl, [
    { text: "Hypothesis. ", options: { bold: true, color: NAVY } },
    { text: "A genome remodelled this broadly does not have to silence p53 evenly. " +
            "If the canonical targets depend on chromatin context more than the metabolic ones do, " +
            "IDH-mutant tumours should show a " },
    { text: "selectively lower canonical arm with the metabolic arm preserved",
      options: { bold: true, color: NAVY } },
    { text: "." },
  ], { x: IN(126), y: IN(366), w: IN(1672), h: IN(84), fontSize: PT(24),
       color: INK, lineSpacingMultiple: 1.45 });

  tx(sl, "The honest gap: 2-HG's established target is demethylation, not acetylation. " +
         "The step from a remodelled epigenome to a weaker acetylation-dependent arm is the " +
         "inference we are testing — not one we are assuming.",
    { x: IN(92), y: IN(494), w: IN(1740), h: IN(66), fontSize: PT(21),
      italic: true, color: MUTE, lineSpacingMultiple: 1.42 });

  tx(sl, "What either answer would change", { x: IN(92), y: IN(592), w: IN(1740), h: IN(44),
    fontSize: PT(28), bold: true, color: NAVY });

  const OUT = [
    [TEAL, "If the canonical arm is down",
     "Radiation and temozolomide would be acting on a blunted damage response. " +
     "Vorasidenib, by clearing 2-HG, might restore it — which would turn the " +
     "combination trials now being planned into a sequencing strategy with a reason behind it."],
    [AMBER, "If the metabolic arm is intact",
     "Ferroptosis stays available as an orthogonal target. SLC7A11 and system xc− " +
     "become candidates for the patients whose damage response is the weakest."],
    [ORANGE, "If there is no selectivity",
     "There is no p53-based reason to re-order therapy, and whatever separates these " +
     "tumours lies elsewhere — which is itself worth identifying before it is mistaken " +
     "for a drug target."],
  ];
  const CW = 560, CL = 92, CG = 32, CTOP = 640, CH = 348;
  OUT.forEach(([c, head, body], i) => {
    const x = CL + i * (CW + CG);
    card(sl, x, CTOP, CW, CH, c);
    sl.addShape(S.roundRect, { x: IN(x + 32), y: IN(CTOP + 30), w: IN(48), h: IN(9),
      rectRadius: 0.03, fill: { color: c }, line: { type: "none" } });
    tx(sl, head, { x: IN(x + 32), y: IN(CTOP + 58), w: IN(CW - 64), h: IN(72),
      fontSize: PT(25), bold: true, color: NAVY, lineSpacingMultiple: 1.2 });
    tx(sl, body, { x: IN(x + 32), y: IN(CTOP + 140), w: IN(CW - 64), h: IN(194),
      fontSize: PT(20), color: INK, lineSpacingMultiple: 1.42 });
  });
  sl.addNotes("The chain along the top is established IDH biology. The hypothesis box is ours, " +
    "and the italic line under it says plainly which step is an inference. " +
    "The three cards are why the project is worth running whichever way it comes out — " +
    "including the null, which is what we got.");
}

pres.addSection({ title: "Background" });
s1(); s2(); s3(); s4();

(async () => {
  await pres.writeFile({ fileName: "/home/claude/slide/idh_p53_background.pptx" });
  const { applyTheme } = require("/root/.claude/skills/synced/4e482337-6843-493c-b96d-d507947518e2_d315e9fd-581b-406c-9727-ddb02268dd2a/pptx/scripts/apply_theme.js");
  await applyTheme("/home/claude/slide/idh_p53_background.pptx", THEME);
  console.log("written");
})();
