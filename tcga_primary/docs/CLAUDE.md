# p53 / IDH / glioma — project context

Drop this at the repo root. A fresh Claude Code session reads it automatically
and starts with the context this conversation built, instead of rediscovering
it. Everything below is either a decision already taken or a trap already hit.

---

## The question

**Is IDH-mutant glioma a naturally occurring human version of the p53-3KR
mouse — a tumour with intact *TP53* in which the acetylation-dependent arm of
p53 has been disabled while the metabolic arm survives?**

The 3KR mouse (Jiang et al., *Nature* 2015, PMC4455927) mutates three
acetylation sites — K117R/K161R/K162R in mouse, corresponding to human K120 and
K164. That mouse loses *CDKN1A* and *BBC3*/PUMA induction, keeps *TIGAR* and
*MDM2* induction, and keeps *SLC7A11* repression. It still suppresses tumours.

If IDH mutation disturbed acetylation, an IDH-mutant *TP53*-wild-type glioma
would be that mouse, in a person. The prediction is differential: canonical
genes fall, metabolic genes hold.

---

## Where the project actually stands

Run before the v2 contract, on TCGA and CPTAC. Treat as the prior.

| Finding | Status |
|---|---|
| Canonical p53 targets lower in IDH-mutant *TP53*-wt glioma (−0.40 and −0.38, two independent runs) | **Holds** |
| Selectivity | **Depends entirely on gene list.** Pre-specified 5 genes → interaction +0.10, p = 0.16. Broad 11 genes → −0.31, p = 2e-07. Same patients. |
| Per-gene 3KR mapping | **Inverted.** *CDKN1A* flat or up (+0.13, +0.27); *TIGAR* −1.22 and *SLC7A11* −0.98 fall hardest. The genes the mouse says are retained fall most; the gene it says is lost does not fall. |
| Route (acetylation vs methylation) | **Untestable.** TCGA has 3 G-CIMP-low *TP53*-wt tumours. |
| Prognostic signal | **None.** Part 4 null within IDH strata; HRs point the wrong way. |
| SLC7A11 and survival | **Null**, well-powered: IDH-wt stratum HR 0.97 [0.81, 1.15], 99 deaths. |
| Measured acetylation (CPTAC) | ρ = −0.53 with p53 output, **opposite** to prediction, and identical in IDH-wild-type (ρ = −0.53, n = 69) so it is **not an IDH effect**. Zero *TP53* acetylation sites across 13,556 sites / 99 tumours. |

### The mechanism problem, stated plainly

2-HG inhibits **α-KG-dependent dioxygenases**: TET enzymes and JmjC histone
demethylases. Both are **demethylases**. The acetylation machinery is not in
that family — acetyltransferases (p300/CBP, TIP60) run on acetyl-CoA, class
I/II HDACs are zinc-dependent, sirtuins are NAD⁺-dependent.

**IDH mutation has a direct methylation mechanism and no direct acetylation
mechanism.** Any acetylation effect is indirect (acetyl-CoA supply, NAD⁺ and
sirtuins, methyl/acetyl competition for the same lysine), and the one indirect
route testable in public data — acetyl-CoA via citrate/isocitrate in CCLE —
failed Gate A at the very start: 1 of 333 tests significant after lineage
adjustment, and it was a control metabolite.

This belongs in the introduction, not the limitations.

---

## The v2 contract — three things to know before running

`gene_sets_v2.json`, version 2.0, locked 2026-12-05. Run it as written; these
are flags, not edits.

### 1. MDM2 is in the wrong arm

The contract puts *MDM2* under `canonical`, described as "lost in p53-3KR
mice". **Jiang et al. report MDM2 as retained.** Against the paper:

| Gene | Contract arm | 3KR evidence |
|---|---|---|
| CDKN1A | canonical | lost — correct |
| BBC3 | canonical | lost — correct |
| PMAIP1 | canonical | lost — correct |
| BAX | canonical | **not tested in 3KR** |
| GADD45A | canonical | **not tested in 3KR** |
| MDM2 | canonical | **RETAINED — wrong arm** |
| TIGAR | metabolic | retained — correct |
| SLC7A11 (−1) | metabolic | repressed — correct, sign correct |
| GLS2, SESN1, SESN2 | metabolic | **not tested in 3KR** |

Three of six canonical genes are correct, two are untested, one is
contradicted. `--sensitivities` runs the version with MDM2 moved so the cost is
visible without touching the lock.

### 2. The contrast test is an improvement — keep it

`selectivity_test` is now the per-tumour contrast (canonical − metabolic)
regressed on IDH. This is better than the stacked two-outcome interaction used
in v1, and it fixes a real bug: in the stacked model every covariate must be
interacted with the outcome or its differential effect loads onto the
interaction term. That bug once produced −0.849 where the truth was −0.173.
Differencing per tumour removes the failure mode entirely.

### 3. The SLC7A11 sign flip is load-bearing

Flipping is biologically right — p53 represses *SLC7A11*. But *SLC7A11* falls
~0.6–1.0 in IDH-mutant tumours, so the flip turns a large fall into a large
positive contribution to the metabolic mean, and **that single conversion is
most of what produced selectivity in the v1 runs**. It is also the gene whose
fall is most plausibly NRF2/redox-driven rather than p53-driven. Pre-registered
now, so defensible — but report `--sensitivities` (b) alongside it.

---

## Data layout and the traps in it

```
repo/
  gene_sets_v2.json
  run_tcga_v2.py
  data/
    TCGA.GBMLGG.sampleMap_HiSeqV2          <- UCSC Xena. NOT in the tarball.
    lgggbm_tcga_pub/
      data_mutations.txt
      data_clinical_patient.txt            AGE, SEX, OS_MONTHS, OS_STATUS
      data_clinical_sample.txt             GRADE, IDH_STATUS, IDH_CODEL_SUBTYPE
```

**The cBioPortal tarball contains no expression data.** Only mutations, CNA and
clinical. Expression comes from Xena, separately. An earlier README claimed
otherwise and it was wrong.

**GRADE is in `data_clinical_sample.txt`, not the patient file.** The v2 model
requires grade; older scripts pointed only at the patient file, found no grade
column and silently dropped it. Both clinical files are mandatory.

**cBioPortal clinical files have 4 commented header rows** before the real
header. `data_mutations.txt` has leading `#` lines too — reading it naively once
produced 11,066 phantom samples.

**Xena barcodes carry a sample-type suffix** (`-01` primary, `-02` recurrent).
The contract says primary tumours only, so filter on `-01` *before* trimming to
the patient stem. The cBioPortal files are already trimmed, so the filter can
only be applied on the expression side.

**TIGAR is filed as `C12orf5` in the Xena matrix.** The v2 alias map handles
this. In v1 a case-sensitive lookup against an upper-cased index silently
dropped it, and the per-gene verdict read "1 of 4" when it should have been
1 of 5.

**Counts you can expect** (real metadata, TP53-wild-type):

- 489 *TP53*-wild-type of 811 with mutation calls
- 193 IDH-mutant, 296 IDH-wild-type
- Subtypes: **164 oligodendroglioma, 29 astrocytoma, 288 IDH-wildtype**
- IDH calls agree 99.3% between curated `IDH_STATUS` and the MAF

**That 164 vs 29 split is the single biggest threat to the headline result.**
Astrocytomas are usually *TP53*-mutant, so the population restriction removes
them, and the IDH-mutant arm becomes ~85% oligodendroglioma. The main
comparison is closer to oligodendroglioma versus glioblastoma than to
"IDH-mutant versus IDH-wild-type, all else equal". Report the subtype breakdown
next to the headline, always.

**Grade is near-collinear with subtype:** oligodendroglioma 81 G2 / 70 G3 / 2
G4; IDH-wildtype 19 G2 / 67 G3 / 419 G4. Adjusting for grade is adjusting for
something that is partly a consequence of IDH. `--sensitivities` (c) drops it.

---

## Commands

```bash
pip3 install pandas numpy scipy statsmodels lifelines matplotlib

# main run — items 1, 2 and 4 in one pass
python3 run_tcga_v2.py \
    --genes      gene_sets_v2.json \
    --expression data/TCGA.GBMLGG.sampleMap_HiSeqV2 \
    --mutations  data/lgggbm_tcga_pub/data_mutations.txt \
    --clinical   data/lgggbm_tcga_pub/data_clinical_patient.txt \
    --samples    data/lgggbm_tcga_pub/data_clinical_sample.txt \
    --outdir     results/tcga_v2 \
    --survival --sensitivities
```

Outputs `tcga_v2_log.txt`, `tcga_v2_results.csv`, `tcga_v2_per_gene.csv`.

Flags: `--idh-source maf` uses IDH1/IDH2 mutation calls instead of the curated
`IDH_STATUS` column; `--keep-nonprimary` disables the `-01` filter.

### Verification built in

The script was checked against real TCGA metadata with a synthetic expression
matrix, twice:

- **planted selective effect** → contrast −0.673, p = 5.7e-13 ✓
- **planted equal-arms effect** → contrast −0.003, p = 0.97 ✓

A planted effect passes and a planted null fails. Re-run both after any change
to scoring or the model.

---

## Conventions

- The **contrast** is the only number that supports the word "selective".
  "Canonical is significant and metabolic is not" is not a test of difference.
- Survival power comes from **deaths, not patients**. Under 10 events is an
  absent test, not a negative one. The IDH-mutant stratum has ~16–18 deaths and
  cannot be read.
- Report **module and per-gene together**. Module averages hide genes moving in
  opposite directions — that is how the v1 selectivity artefact arose.
- Both partners must see the same **contract hash** before comparing numbers.
  The script prints it from a SHA-256 of the JSON bytes.
- Negative results are reported, not dropped. The audit trail of pre-specified
  gates is what makes the negative credible.

---

## Not done

- **GSEA** — `milestone1/scripts/tcga/analyze_gsea_idh_tp53wt.py` is not in this
  context. Needs to be pointed at the v2 model's residuals or ranked gene list.
- **GLASS replication** — downloaded, never run. Filter to one sample per
  patient (primaries only) first; GLASS is longitudinal and the identifiers do
  not collapse automatically.
- **Normal-brain comparison** — Xena TCGA/GTEx TOIL recompute, to settle whether
  IDH-mutant tumours are genuinely low on *SLC7A11* or merely less elevated.
  One protein-level study reports the opposite direction to our mRNA result.
- **CPTAC acetylome mediation** — the formal version.
