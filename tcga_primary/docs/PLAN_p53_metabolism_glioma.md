# p53, mitochondrial metabolism and IDH1/2 in glioma
## An executable in-silico plan

> **The research question.** Does the supply of acetyl groups set p53's functional output in human glioma, and does that supply vary across the tumour in a way we can map? If it does, do *TP53* loss and *IDH1/2* mutation both act through the shared citrate/isocitrate pool that feeds it?
>
> *Revised from a redox/NADPH framing on measurability grounds — see §0c. The redox version is retained as a bulk-only secondary arm.*

---

## 0. Novelty check — what already exists

I ran ten targeted PubMed axes plus repository queries. Full table: `novelty_scan.csv`.

**Occupied ground (do not re-do):**

- **Spatial transcriptomics + spatial metabolomics in glioma** — only 14 papers exist, but two are close to your framing. Ravi and colleagues (Freiburg) integrated spatially resolved transcriptomics with metabolomics in glioblastoma and specifically linked hypoxia to accumulation of **genomic instability** — the same logical move you are proposing, but organised around hypoxia rather than p53. A 2025 preprint (*Integrated single cell spatial multi-omics landscape of WHO grades 2–4 diffuse gliomas*) maps locoregional metabolomic regulators of glioma growth across grades.
- **Method for metabolite + mutation + transcript on one section** already exists: simultaneous MALDI-MSI, whole-exome and transcriptome from a single FFPE section (PMID 36045222). Use it as prior art, not competition.
- **Metabolite → mutational signature** is an established *concept* (colibactin, acetaldehyde, and a glycolytic metabolite that bypasses two-hit suppression of BRCA2, PMID 38608703) — but has never been applied to p53 or to brain.
- **p53 ↔ metabolism reciprocity** is well described mechanistically, including your linked ME1/ME2 paper, and p53 nutrient-sensitive PTMs (acetyl-CoA, UDP-GlcNAc, SAM) have ~70 papers — almost all liver, bladder, autophagy.

**Genuine gaps (your opening):**

Each row below is one PubMed search that requires **all** of its concepts to appear together in a paper's title or abstract. The number is how many papers in all of PubMed satisfy it. A low number means that specific *combination* has not been written about — not that the individual topics are unstudied. For the 0-hit row: p53 alone returns 118,800 papers, acetyl-CoA alone 15,868, p53 + acetylation 1,815, p53 + acetylation + acetyl-CoA 19, p53 + acetylation + brain/glioma 67 — and all four together, **0**. Both halves of the question are active fields; nobody has joined them in brain.

| Gap | PubMed hits |
|---|---|
| p53 acetylation + acetyl-CoA + glioma/brain | **0** |
| p53 + mitochondria + glioma + metabolomics/transcriptomics | 3 (one prognostic signature paper) |
| *TP53* + *IDH1/2* + glioma + metabolism — shared-metabolite triangulation | 14, all reviews or prognostic models |
| Genome-scale metabolic models in glioma at single-cell/spatial resolution | 4, all bulk |

**Verdict:** the integration *technology* is taken; the **p53-centred question in brain is open**, and the *TP53*–*IDH* triangulation is untouched. Frame the project as the biology, not the method.

---

## 0a. Correction: the choice of modification axis was biased, and has been redone

The first novelty scan ran a narrow acetyl-CoA query, it returned 0, and the aim was built around that zero. Every subsequent search inherited that framing instead of testing it. A zero in one query is not evidence that the axis is the best one — it can just mean the query was narrow.

All nine nutrient-sensitive p53 modification axes have now been scanned with **symmetric** nested queries (`ptm_axis_scan.csv`, figure `ptm_axis_scan.png`): p53 + modification → + metabolite/enzyme → + brain → all four. Three corrections follow.

**1. Acetylation is not the emptiest axis.** At matched query breadth it returns **19** papers at the full intersection — more occupied than O-GlcNAcylation (**0**), SAM-methylation (**1**), succinylation (**2**), lactylation (**2**) and cysteine-redox (**7**). The original "0" was an artefact of query narrowness.

**2. Two of my counts were inflated by loose OR-terms.** The redox axis returned 1,520 at the metabolite level only because the term list included "reactive oxygen", which matches the whole generic p53-and-ROS-in-glioma literature. Tightened to actual protein-level redox modification: **205** p53 papers, **7** with NADPH/GSH in brain. Same problem for lipid adducts (1,880 → **14** for genuine 4-HNE–p53 adducts).

**3. Acetylation's real advantage is measurability, not novelty — and I should have said so.** CPTAC GBM measures the acetylome, phosphoproteome and glycoproteome. Methylation, succinylation, lactylation and ADP-ribosylation have **no platform** in any human glioma cohort, so their emptiness is unexploitable in silico. That is a legitimate reason to favour acetylation; it is not the reason I gave.

### The axis that should be primary is the redox/NADPH axis

It scores best on the criterion I failed to apply — **grounding in your own references**:

- Your cited *Nature* paper (PMID 23334421) has p53 directly repressing **ME1/ME2**, the malic enzymes that generate cytosolic **NADPH**.
- **IDH1** is the other principal cytosolic NADPH source; IDH1-mutant glioma rewires that same pool and produces 2-HG.
- p53's DNA-binding domain is genuinely redox- and zinc-sensitive — an established mechanism, not a speculative one (205 papers), with only **7** touching NADPH/GSH in brain.
- The substrate side **is measured**: GSH/GSSG and NADPH-linked metabolites sit in the CPTAC metabolome.

Crucially, this axis **collapses WP2 and WP4 into one question.** The shared mitochondrial node that the triangulation arm was hypothesising is NADPH — reached by ME1/ME2 under p53 control from one side and by IDH1/2 from the other. Under the acetylation framing those were two disconnected arms; under the redox framing they are one axis measured twice. Only 14 papers touch p53 redox/zinc with IDH or 2-HG at all.

**Consequence for the design:** WP2 no longer picks one modification. It tests all three PTM fractions CPTAC actually measures against the metabolome in one model family under one FDR correction, with the redox/NADPH axis as the biological spine. See the rewritten WP2.

---

## 0c. Pivot back to acetylation, on measurability grounds (supersedes §0a's axis choice)

§0a moved the primary axis from acetylation to redox/NADPH on grounds of novelty and grounding in the user's own references. That reasoning still holds on its own terms, but it was made **before** the imaging data was tested. Testing it changed the answer. See `ACETYLATION_PIVOT.md` and `acetylation_route.png`.

**The deciding fact:** the spatial instrument cannot see the redox axis at all. In a real negative-mode brain MALDI acquisition, NADPH, NADP⁺ and GSSG are all absent from the annotation list. A spatial arm built on that axis has nothing to map.

**Acetyl-CoA is equally invisible — but it is bracketed by two strong signals.**

| Node | Role | Detected |
|---|---|---|
| Glucose | carbon source | FDR 5%, MSM 0.96 |
| **Citrate / isocitrate** | *ACLY* splits citrate → cytosolic acetyl-CoA | **FDR 5%, MSM 0.65** |
| Acetyl-CoA | the acetyl donor itself | **absent** |
| **N-acetylaspartate (NAA)** | *NAT8L* transfers the acetyl group onto aspartate | **FDR 5%, MSM 0.92** — 2nd strongest in the dataset |
| Aspartate | NAA's other substrate | FDR 10%, MSM 0.54 |

Input and output are both measurable, so acetyl supply can be bracketed spatially even though the donor cannot be seen.

**The *TP53*×*IDH* link survives the pivot.** Citrate and isocitrate are isomers reported as one peak (C₆H₈O₇). Citrate feeds *ACLY*; isocitrate is *IDH1*'s substrate. The two genes still converge on a single measurable node — citrate/isocitrate instead of NADPH.

**Costs, stated plainly:**
1. **NAA is a neuronal product.** Falling NAA in glioma usually means neuronal loss, not a tumour-intrinsic acetyl-supply change. NAA maps must be adjusted for cell composition using the WP3 deconvolution before any metabolic reading — otherwise the result is neuronal density relabelled as metabolism. This is the single largest threat to the spatial arm and belongs in the go/no-go.
2. **Citrate and isocitrate cannot be separated**, which is convenient for linking the two stories and awkward for attributing a change to either.
3. **Novelty drops**: 19 papers at the full intersection vs 7 for redox (`ptm_axis_scan.csv`).
4. The detectability evidence is **mouse brain**, establishing instrument capability only — not tumour biology.

**What is gained:** CPTAC's acetylome (n=111 and n=118, with measured metabolome on the same tumours) moves from a side arm to the main measurement, and the spatial arm gains two mappable molecules where it previously had none. The redox/NADPH arm is retained as a **bulk-only secondary analysis** — CPTAC's metabolome does measure GSH/GSSG, so it remains testable there; it simply cannot be mapped.

---

## 0b. Why has nobody done this? Three reasons — one has expired, two are real

A gap can be an opportunity or a graveyard. I searched for the tombstones. All three reasons below are load-bearing for the design.

### Reason 1 — No data (expired in 2021, and this changes the plan)

You cannot see a post-translational modification in a transcriptome, and until recently there was no human glioma acetylome. **There is now.** The CPTAC glioblastoma proteogenomic study (PMID 33577785) released, on the same tumours:

| Study | Acetylome | Metabolome | Lipidome | Proteome |
|---|---|---|---|---|
| GBM **Discovery** | PDC000245, n=111 | PDC000552, n=83 | PDC000553, n=83 | PDC000204, n=111 |
| GBM **Confirmatory** | PDC000450, n=118 | PDC000546, n=85 | PDC000547 | PDC000446, n=118 |

That is **~83 tumours with measured lysine acetylation and measured metabolites in the same sample, plus an independent ~85-tumour replication cohort**, with *TP53* and *IDH* genotype and transcriptome attached. The paper itself reports that histone H2B acetylation in classical-like and immune-low GBM is driven largely by BRDs, CREBBP and EP300, and that IDH-mutant tumours show distinct global metabolic changes — i.e. the acetylation–metabolism axis is *visible* in these data and was not pursued for p53. **This converts the primary aim from inference to measurement.** It is the single most important finding of this scan and it supersedes the limitation I originally wrote in §6.

### Reason 2 — Substrate supply is probably not the rate-limiting step for p53 specifically (real, and it predicts a null)

Two facts, both from the literature rather than from reasoning:

- Lysine acetylation "occurs at low stoichiometry at its target sites" proteome-wide (PMID 34905167) — most copies of most proteins are unmodified at any moment.
- Histone acetylation is now understood to be large enough to act as an **acetate reservoir that feeds back into acetyl-CoA pools** (PMID 39516127). Histones are not a passive readout of the pool; they are a substantial fraction of it.

Put together: histones are an enormous acetyl sink relative to p53, which is a low-abundance, short-lived protein. A change in acetyl-CoA availability will register in histones long before — and possibly instead of — p53. p53 acetylation is more plausibly controlled by **HAT recruitment (p300/CBP targeting) and deacetylase activity (SIRT1, HDAC1)** than by bulk substrate supply.

**This is the same structural failure shape as the substrate-pool test in the deamination thread: metabolism has levers on the writer and the eraser, but not necessarily on the reaction.** Design for it: put the writer/eraser expression axis and the cofactor-availability axis in the *same* model, so a null on availability with a live writer/eraser term is an interpretable result rather than a dead end. And use **histone acetylation as the positive control** — if the acetyl-CoA axis does not move histone acetylation in these data, it will not move p53, and you have learned that cheaply in week 2.

### Reason 3 — The field answered a nearby question with mouse genetics, and moved on (real, and it dictates the readout)

Gu's lab built the acetylation-defective **p53-3KR** knock-in mouse. Result (PMID 25799988, *Nature* 2015): 3KR p53 **fails to induce cell-cycle arrest, senescence and apoptosis**, yet **fully retains** repression of *SLC7A11* and induction of ferroptosis, and still suppresses tumour growth. A companion finding (PMID 27626385) showed C-terminal acetylation works by releasing p53 from the repressor SET rather than by directly driving transactivation.

Two consequences you must build in:

1. **Split the readout.** The canonical p53 targets (*CDKN1A, BBC3, PMAIP1, MDM2*) are acetylation-**dependent**; the metabolic targets (*SLC7A11*, and by extension the TIGAR/GLS2 arm) are acetylation-**independent**. Scoring one mixed "p53 pathway" gene set — Hallmark P53_PATHWAY contains both — will dilute the effect toward zero. Score the two modules separately; the *contrast* between them is the acetylation-sensitive signal.
2. **Do not use tumour suppression as the phenotype.** The 3KR mouse suppresses tumours without acetylation-dependent output. Survival association is the wrong endpoint for this mechanism.

Reason 3 also explains the attention gap honestly: after in-vivo genetics settled whether p53 acetylation matters, a correlative human-tumour study looked like a weaker version of an answered question. What was *not* asked is whether the **metabolic state of the tumour** sets that acetylation in human brain — which needs the metabolome, which only arrived with CPTAC.

---

## 1. The reframe you must make before writing any code

Your aim — "the precise method by which the p53 gene is modified, and whether metabolites can induce such a mutation" — is actually **three different questions** that need different data and cannot be answered by the same analysis. Deciding this now prevents a dead end later.

| | Question | In-silico answerable? |
|---|---|---|
| **(a)** Somatic **mutation** of *TP53* (DNA sequence change) | Does metabolic state shift the mutational *process* that generates *TP53* hotspots? | **Partly.** A metabolite cannot target one gene. But *TP53*'s hotspot codons (R175, R248, R273, R282) sit at **methylated CpGs** and arise by C→T deamination (COSMIC SBS1, the clock-like mitotic signature). You can test whether metabolic state covaries with SBS1 exposure and hence hotspot share. |
| **(b)** **Epigenetic/expression** modification of the locus | Is p53 *pathway output* metabolically modulated? | **Yes, well.** *TP53* promoter methylation is rare; the informative readout is regulon activity (p53 target genes) plus *MDM2/MDM4/CDKN2A*. |
| **(c)** **Post-translational** modification of p53 protein | Redox/cysteine state of the DNA-binding domain (cytosolic NADPH, GSH/GSSG — the axis in your own reference); plus the three modification classes CPTAC actually measures: acetylation (K120/K164/K320/K370–382), phosphorylation (S15/S20/S46/S392), O-linked glycosylation | **Yes, and partly as direct measurement.** This is where the Wellen & Thompson reciprocity operates. Contrary to the original version of this plan, RNA is *not* the only route: CPTAC GBM measures acetylome, phosphoproteome and glycoproteome on tumours that also have a measured metabolome (§0b Reason 1). Cofactor score → p53 regulon output remains the inference chain only where site-level data is absent. |

**Recommendation: make (c) the primary aim and (a) the secondary aim.** (c) is mechanistically specific and matches your linked references; (a) is high-risk and inherits a known trap (below). Note that the *axis within* (c) was re-chosen after a symmetric re-scan — it is the redox/NADPH axis, not acetylation (§0a), and the "0-hit gap" language in the original version of this section was an artefact of one narrow query.

---

## 2. Data you can actually use

Verified reachable and modality-audited — see `data_inventory.csv` and the inventory figure. Revised headline: **one cohort covers every modality except spatial position.**

**Measured PTM + measured metabolites, same tumours — start here (added after the §0b scan)**
- **CPTAC GBM Discovery**: acetylome `PDC000245` (n=111), metabolome `PDC000552` (n=83), lipidome `PDC000553` (n=83), proteome `PDC000204` (n=111), phosphoproteome `PDC000205` — plus transcriptome and *TP53*/*IDH* genotype. **n≈83 with acetylome ∩ metabolome.**
- **CPTAC GBM Confirmatory**: acetylome `PDC000450` (n=118), metabolome `PDC000546` (n=85), proteome `PDC000446` — **an independent replication cohort for the same test.** Having discovery + confirmation in one released resource is unusual; use it.
- Access: Proteomic Data Commons (`pdc.cancer.gov`, GraphQL API, allowlisted). No embargo on any of the above. Primary reference PMID 33577785.

**Measured metabolites (the piece most projects fake with expression proxies)**
- **Metabolomics Workbench ST005093 (metabolome) + ST005089 (lipidome)**, UT Southwestern: **91 human samples — 35 IDH-WT WHO grade 4, 29 IDH-mutant, 27 non-glioma brain**, with IDH status as a supplied factor. This is your metabolite ground truth.
- **ST000302** (IDH1/glioma fluxomics), **ST000312**, **ST000820** (2-HG in IDH1-mutant models) for IDH-specific validation.
- **GSE287629/630/631 + ST003065** (needle-core biopsies, Brigham): ~31 GBM samples with metabolome **and** transcriptome from the same biopsy. Small, but the only sample-level matched human set.

**Genotype + transcriptome + methylation at scale**
- **`glioma_mskcc_2019`** (cBioPortal, n=1004) — **use this as the design cohort.** All four *TP53*×*IDH* cells are populated: TP53-only 190, both 215, IDH-only 146, neither 453.
- **`difg_tcga_gdc`** (n=530) — transcriptome + 450k methylation + mutations; use for the molecular work, *not* for the 2×2 (see §3).
- **`difg_glass`** (n=693) — longitudinal, primary→recurrence, for temporal ordering.

**Allen Institute (your spatial/anatomical backbone)**
- **Ivy GAP**, `api.brain-map.org` products **17** (`Gbm`) and **29** (`HumanGBMRNASeq`): anatomic-structure-specific RNA-seq + ISH across *leading edge, infiltrating tumour, cellular tumour, perinecrotic zone, pseudopalisading cells, microvascular proliferation, hyperplastic vessels*. **These seven structures are your visual coordinate system** — the axis along which you plot every metabolic and p53 score.
- **Allen Human Brain Microarray** (product 2) — normal-brain baseline.
- **Allen Brain Cell Atlas** (S3, whole-human-brain MERFISH + scRNA-seq) — deconvolution reference for normal brain cell types.

**Spatial transcriptomics (glioma)**
- `GSE316917` / `GSE318562` / `GSE318564` / `GSE335275` — GBM core-to-edge Visium (~50 sections).
- **`GSE341225`** — spatial organisation of **IDH-mutant** glioma, 18 sections. Directly serves the triangulation arm.

**What does not exist, and you need to plan around it**
- **Human glioma spatial metabolomics is essentially unavailable publicly**: METASPACE holds **one** human glioma MSI dataset (`2025-06-03_11h25m11s`, `glioma_tma_c`, positive mode). Everything else brain is mouse or organoid. You cannot build a spatial metabolite atlas of human glioma from public data.
- **SM-Scope, the integration framework from the Heidelberg thesis you linked, is not public.** The thesis (Bishoy Wadie, Alexandrov lab, EMBL/Heidelberg; DOI 10.11588/heidok.00038118) is **embargoed until 12 Feb 2027**, `SM-Scope` returns 0 PubMed hits and no GitHub repository. His other two tools *are* out: **METASPACE-ML** (PMID 39438443) and **S2IsoMEr** (PMID 40502442, R package). **Action in week 1: email the Alexandrov lab for the SM-Scope preprint and code.** Substitute below if they decline.

---

## 3. The two traps this project will fall into (both already observable)

**Trap 1 — *TP53* and *IDH* are collinear in glioma.** I measured this in `difg_tcga_gdc` (n=530): *TP53*-mut and *IDH*-mut co-occur at **Fisher OR = 5.7, p = 3×10⁻¹²**; 93% of *TP53*-mutant diffuse gliomas are also *IDH*-mutant, and the critical **IDH-WT / TP53-mut cell holds only n = 18**. A triangulation run in TCGA diffuse glioma alone is unidentifiable by construction. *Fix:* run the 2×2 in `glioma_mskcc_2019` (all cells ≥146), and add `gbm_tcga_gdc` (96 IDH-WT/TP53-mut) as the IDH-WT anchor.

**Trap 2 — cross-sectional bulk data cannot order metabolic state and mutation.** A mutation acquired in a precursor cell precedes the metabolic state you measure in the tumour; correlations will be real and causally backwards. *Fix (carry over the design that worked before):* put the **dose term** (measured metabolite level) and the **genotype term** in the **same model**. A surviving genotype term with a null dose term rules out the substrate-pool mechanism specifically, rather than merely failing to detect. Always covary **proliferation score and tumour purity** — global chromatin state, proliferation and genotype are near-collinear in bulk glioma.

---

## 4. Work packages

### WP0 — Scaffold and acquisition · 2 weeks
- Environment: `scanpy`, `squidpy`, `anndata`, `decoupler`, `cobrapy`, `mofapy2`, `mixOmics`(R), `SigProfilerAssignment`, `pyComBat`.
- Pull: MW ST005093/ST005089 (REST `/rest/study/...`), MSK/TCGA/GLASS via cBioPortal + GDC APIs, Ivy GAP via `api.brain-map.org`, Visium sets from GEO, ABC Atlas from S3.
- **Deliverable:** `raw/` manifest with checksums; one AnnData per spatial section; one tidy metabolite matrix (91 × m).
- **Go/no-go:** ≥150 confidently annotated metabolites in ST005093 after METASPACE-ML/S2IsoMEr-style ambiguity filtering. Below that, drop to targeted pathway-level analysis.

### WP1 — Metabolic state from transcriptomes, calibrated against measured metabolites · 4 weeks
This is the integration step, and the honest version of it. Because the metabolome (ST005093) and the large transcriptome cohorts are **different samples**, do not force a naive joint embedding — **calibrate, then transfer**.
1. Build context-specific genome-scale models per sample from bulk/spatial transcriptomes: **Human-GEM + `cobrapy`** with **iMAT/tINIT**; per-cell/per-spot fluxes with **COMPASS** and **scFEA**.
2. Compute six **cofactor-availability scores** (`decoupler` over curated gene sets): acetyl-CoA (*ACLY, ACSS2, PDHA1, CS, ACAT1*), SAM (*MAT2A, MAT2B, AHCY, MTR*), UDP-GlcNAc (*GFPT1/2, OGT, OGA*), NAD⁺ (*NAMPT, NMNAT1-3, SIRT1-7*), NADPH (*IDH1, ME1, G6PD, PGD, NNT*), α-KG (*IDH2, IDH3A, GLUD1, GOT1/2, OGDH*).
3. **Calibration:** in the IDH-stratified groups shared by both datasets, test predicted flux/pool vs **measured** metabolite level (Spearman, per metabolite, BH-corrected). Report the calibration curve honestly.
4. Where samples *are* matched (GSE287629-31 + ST003065, n≈31): **MOFA+** and **DIABLO/sPLS** for a true joint latent space.
- **Deliverable:** `metabolic_state.parquet` (sample × score), calibration figure.
- **Go/no-go:** ≥20% of measured metabolites show |ρ|>0.3 vs their predicted counterpart. If not, the flux layer is decorative — report that as a result and proceed with measured metabolites only.

**Tooling note — Virtual Metabolic Human (vmh.life), probed directly.** Use it for the *identifier layer* of step 3, not as the modelling engine.
- **Do use:** its SPARQL endpoint (`/api/public/sparql`, no auth, 100 req/hr) resolves HMDB/KEGG/ChEBI/InChIKey ↔ model metabolite abbreviations in both directions — verified on `nadph`, `gthrd`, `gthox`, `accoa`, `akg`. This is exactly the mapping that makes or breaks the calibration. Batch with `VALUES { ... }` blocks; unbounded queries return 504.
- **Do use:** `/metabolomicsUpload` maps raw feature tables to VMH metabolites and accepts **Metabolon .xlsx by COMP_ID** and **Biocrates .xlsx by HMDB**. Check which platform CPTAC used for `PDC000552`; if Metabolon HD4, this is a direct path.
- **Do not expect** metabolite → reaction → gene traversal from the SPARQL graph. Gene nodes carry only `symbol`/`entrezId`/`geneName` with **no edges in either direction**, and reactions expose only a `formula` string with no participant edges. GPR rules must come from the downloaded reconstruction and be traversed in `cobrapy`.
- **Gotcha that would bite WP4 silently:** **(R)-2-hydroxyglutarate (`ahgR`) has no HMDB cross-reference** — only (S)-2-HG (`ahgS`) does. D-2-HG is the IDH1-mutant oncometabolite and your central triangulation readout; an HMDB-keyed automatic join **will drop it without erroring**. Map it by name or InChIKey and verify by hand.
- **Analytical warning for the NADPH cofactor score (step 2).** Of 786 human reactions whose formula contains `nadph`, the dominant subsystems are fatty-acid synthesis (101), bile-acid synthesis (87), steroid metabolism (79) and cholesterol metabolism (49) — i.e. model NADPH demand is overwhelmingly **biosynthetic**, not antioxidant. A single undifferentiated NADPH score will be driven by lipogenesis and will *not* measure the redox-buffering arm the primary aim is about. **Split the NADPH score into biosynthetic vs antioxidant demand** (or anchor it on GSH/GSSG directly), otherwise the spine of WP2 is confounded at the point of construction.

### WP2 — Primary aim: nutrient-sensitive p53 modification · 4 weeks
**Run this on CPTAC GBM first (measured), then extend to the transcriptome cohorts (inferred).** See §0b Reason 1.

- **WP2a — measured, CPTAC GBM. Three PTM fractions, not one** (see §0a). Inputs: acetylome `PDC000245` + phosphoproteome `PDC000205` + glycoproteome `PDC000454` + metabolome `PDC000552` + proteome `PDC000204`, n≈83 shared cases; replicate in `PDC000450/448/546`, n≈85.
  - Run the same model with each PTM fraction as the dependent variable, under a **single BH correction across all three fractions**. This costs one extra afternoon and removes axis-selection bias from the result: you report which fraction responds to the metabolome, rather than asserting one in advance.
  - Caveat to check, not assume: the glycoproteome is TMT11 intact-glycopeptide (n=118) and is probably **N**-linked, so it may not contain O-GlcNAc sites. Verify before counting it as the O-GlcNAc arm.
  - **Redox spine (the biologically primary arm).** Independently of the PTM fractions, build the NADPH/GSH axis from the measured metabolome: GSH/GSSG ratio, NADP⁺-linked metabolites, plus *ME1/ME2* and *IDH1* protein abundance from `PDC000204`. Regress p53 transcriptional output on it. This is the arm grounded in your own cited *Nature* paper, and it is the same axis WP4 tests — run them as one analysis, not two.
  - **First gate (week 2, cheap, decides the whole arm):** grep the acetylome site table for TP53 acetyl-lysine peptides (K120, K164, K320, K370, K372, K373, K381, K382). p53 is low-abundance and acetyl stoichiometry is low (§0b Reason 2) — **expect it to be absent.** If present: you have direct human measurement of the thing you set out to study, and that is the paper. If absent: fall back to the **global acetylation index** (median acetyl-site intensity, and the histone-H2B/H3/H4 subset separately) as the dependent variable — still a measured PTM, still in human glioma, still never regressed on the metabolome.
  - **Positive control, same cell:** does the acetyl-CoA-related metabolite axis predict *histone* acetylation? If no, it will not predict p53, and you stop here having learned it in week 2 rather than month 6.
- **WP2b — inferred, transcriptome cohorts.** Readout: p53 regulon activity from `decoupler` + CollecTRI, plus the Fischer curated direct-target list. Restrict to *TP53*-**wildtype** tumours (a mutant p53 has no interpretable output).
  - **Score the two p53 modules separately, never pooled** (§0b Reason 3): acetylation-dependent (*CDKN1A, BBC3, PMAIP1, MDM2, GADD45A*) vs acetylation-independent metabolic (*SLC7A11, TIGAR, GLS2*). Do **not** use Hallmark P53_PATHWAY as the primary readout — it mixes both and dilutes the effect. The dependent/independent **contrast** is the acetylation-sensitive signal.
- **Model (both arms):** `p53_output ~ acetyl-CoA score + NAD⁺ score + UDP-GlcNAc score + SAM score + proliferation + purity + grade + IDH status`, with the PTM-writer/eraser axis (*EP300/CREBBP, SIRT1, HDAC1, OGT/OGA, SETD7, SMYD2*) as interaction terms. In WP2a use measured metabolite abundances in place of the transcriptome-derived scores.
- **Mitochondrial arm:** p53's mitochondrial effector module (*SCO2, TIGAR, GLS2, SOD2, RRM2B, TFAM, MIEAP*) plus mtDNA copy number and OXPHOS complex transcripts, to close the loop back to your ME1/ME2 reference.
- **Deliverable:** coefficient forest plot, `p53_metabolic_model.csv`.
- **Go/no-go:** at least one cofactor term survives BH q<0.05 with proliferation and purity in the model.

### WP3 — Visual mapping: the cancer environment · 4–6 weeks
This is the aim you flagged as most important, and Allen data is what makes it work.
1. Deconvolve Visium sections with **cell2location** (reference: ABC Atlas normal brain + a glioma-state reference).
2. Project **Ivy GAP's seven anatomic structures** onto each section by transcriptional signature transfer — giving every spot an anatomical label.
3. Score each spot for the six cofactor axes, COMPASS fluxes, and p53 regulon activity.
4. **The core visual:** cofactor availability and p53 output as a function of anatomical position — leading edge → infiltrating → cellular tumour → perinecrotic → pseudopalisading. Render as (i) spatial heatmaps per section, (ii) a structure-ordered ridgeline of each score, (iii) a metabolite–gene correlation map restricted to spatially adjacent spots.
5. Spatial factor decomposition with **MEFISTO** (MOFA with spatial covariance) — the closest public substitute for SM-Scope. For genuine ST↔MSI section alignment, **haCCA** or the "one section, two worlds" registration method.
- **Deliverable:** `figures/spatial_*.png`, `spatial_scores.h5ad` (checkpoint).
- **Go/no-go:** cofactor scores must show structure-dependent variation exceeding section-to-section batch variance.

**MALDI-MSI: the only technique that closes the spatial-metabolite gap, assessed.** (`msi_route.csv`, `msi_target_analytes.csv`)

The gap identified in the tooling survey — no measured metabolites with spatial position in human glioma — has exactly one instrument answer: mass-spectrometry imaging. The technique is mature and the *method* risk for this project is low; the *data* does not exist publicly.

- **Public data is effectively absent.** METASPACE holds **one** glioma dataset (`glioma_tma_c`, id `2025-06-03_11h25m11s`) out of nine human-brain datasets total (the rest: one organoid, four Alzheimer, three *Hexb* model, one unspecified). And it is **unusable here on polarity grounds**: it was acquired in POSITIVE mode, whereas every analyte on the primary axis is an acidic anion read as [M-H]⁻ in NEGATIVE mode — 2-HG 147.0299, malate 133.0142, α-KG 145.0142, GSH 306.0765, GSSG 611.1447, NADP⁺ 742.0682, NADPH 744.0838, acetyl-CoA 808.1185.
- **Read `PMID 40654923` before anything else** (bioRxiv 2025, integrated single-cell spatial multi-omics across WHO grades 2–4 diffuse gliomas). It is simultaneously the closest existing dataset and the principal scooping risk for WP3.
- **The right protocol if a collaborator exists:** Spatial Multimodal Analysis, `PMID 37667091` (Nat Biotechnol 2023) — MALDI-MSI and Visium on the *same* section, which removes registration guesswork entirely. This cannot be executed in silico; it is a collaboration ask, not a build.
- **2-HG imaging is proven**, including absolute on-tissue quantification (`PMID 34224582`), rapid frozen-section detection in IDH-mutant tumours (`PMID 29499756`) and intraoperative mapping (`PMID 24982150`). Only five papers, so the field is small — but the WP4 readout is not methodologically speculative.

**Two analytical limits to write into the methods now, not discover later:**
1. **m/z 147.0299 is not D-2-HG.** (R)-2-HG, (S)-2-HG and 3-hydroxyglutarate are all C₅H₈O₅ — three distinct metabolites, one peak. Enantiomers cannot be separated by mass at any resolution, and 3-HG needs chromatography or MS/MS. In IDH-mutant tumour the accumulating species is overwhelmingly D-2-HG so the interpretation is defensible, but it is an interpretation and must be stated as one. This is the same three-way ambiguity VMH exposes as `ahgR` / `ahgS` / `glutar3oh`.
2. **A GSH/GSSG ratio from tissue imaging may be a handling artefact.** GSH oxidises to GSSG during collection, freezing and matrix application. Detection is routine (~530 papers pair MALDI with glutathione) but the *ratio* is fragile, and the ratio is precisely what the redox spine of WP2 rests on. If the redox arm is ever run on imaging data rather than CPTAC's bulk metabolome, it needs an oxidation-control series (e.g. N-ethylmaleimide trapping) or the ratio must be abandoned in favour of absolute GSSG.

**Empirical check against a real negative-mode brain acquisition** (`msi_detectability.png`, `msi_detectability_mousebrain.csv`). METASPACE dataset `2025-09-15_21h36m04s` (mouse brain, Orbitrap, DAN+HCl, CoreMetabolome v3) is the right instrument configuration and it confirms both limits above by measurement rather than argument:
- **Substrates are visible, cofactors are not.** Glutamate MSM 0.89 (FDR 5%), isocitrate 0.65, G6P 0.42, malate 0.10, α-KG 0.03. But **GSSG, NADP⁺, NADPH and acetyl-CoA are absent from the annotation list entirely**, and 2-HG appears only at FDR 50% with MSM 0.013 — noise. GSH is detected (0.48, FDR 10%) *without* GSSG, so the GSH/GSSG ratio cannot be formed at all from this kind of acquisition. The cofactor pools must stay predicted; imaging will not measure them.
- **Use the ascorbate couple instead.** Ascorbate (0.38, FDR 10%) **and** dehydroascorbate (0.65, FDR 5%) are both detected. If a spatially-resolved redox readout is needed, this is the couple that is actually measurable in brain; it carries the same oxidation-during-handling caveat but at least both halves are present.
- **Realistic spatial target list:** glutamate, N-acetylaspartate, taurine, glucose, isocitrate, ascorbate/dehydroascorbate, G6P, malate. Not NADPH, not GSSG, not acetyl-CoA.
- **CoreMetabolome v3 lists five candidates for C₅H₈O₅** — ribonolactone, 3-hydroxyglutaric acid, citramalic acid, D-2-HG and L-2-HG. The database itself states that m/z 147.0299 is not an identification.
- **Curate the top of any FDR-sorted list.** The highest-scoring annotation here (MSM 0.98) is gentisic acid, C₇H₆O₄ — formula-identical to 2,5-dihydroxybenzoic acid, a standard MALDI matrix; several other high scorers read as detergent or plasticizer contaminants. A high MSM is evidence of a clean spatial-spectral match, not of biology.

**Software:** there is no MSI skill installed in this workspace. Installable: `pyimzml` (imzML parsing), the `metaspace2020` Python client, and `Cardinal` (R/Bioconductor) for segmentation and statistics.

### WP4 — Triangulation: p53 ↔ IDH1/2 shared mitochondrial node · 4 weeks
**Hypothesis worth testing:** the shared node is **cytosolic NADPH supply**. IDH1 and ME1 are, with the pentose phosphate pathway, the principal cytosolic NADPH sources; your linked Nature paper puts ME1/ME2 under direct p53 repression, and IDH1 mutation rewires the same redox pool while producing 2-HG. So p53 and IDH1/2 plausibly converge on NADPH/α-KG availability, which in turn governs both α-KG-dependent dioxygenases (TET/KDM) and oxidative-damage buffering.
- **Design:** 2×2 *TP53* × *IDH* in `glioma_mskcc_2019` (n=1004; cells 190/215/146/453), replicated in `difg_glass`.
- **Test:** is the NADPH/α-KG axis non-additive across genotypes (interaction term), and is the measured-metabolite counterpart (ST005093, IDH-stratified) consistent?
- **Secondary (aim (a)):** extract SBS exposures with `SigProfilerAssignment` (COSMIC v3.4); test whether SBS1 exposure and *TP53* CpG-hotspot share covary with the one-carbon/SAM axis, with the dose-and-genotype-in-one-model discipline from §3.
- **Deliverable:** interaction plot, `triangulation_results.csv`.
- **Go/no-go:** interaction term q<0.05 in MSK **and** directionally consistent in GLASS. One cohort alone is not a result.

---

## 5. Timeline and effort

| Phase | Weeks | Gate |
|---|---|---|
| WP0 scaffold + acquisition | 1–2 | metabolite annotation count |
| WP1 integration + calibration | 3–6 | flux–metabolite concordance |
| WP2 primary p53 aim | 7–10 | ≥1 cofactor term survives |
| WP3 spatial mapping | 9–14 (overlaps) | structure > batch variance |
| WP4 triangulation | 15–18 | replication in GLASS |
| Writing | 19–22 | — |

~5 months at research-project pace. WP1 and WP3 are the compute-heavy parts (COMPASS and cell2location); everything else fits on a laptop.

---

## 5. RECOMMENDED EXECUTION PATH — read this before §5a

The work packages in §4 describe the full project. For a time-boxed first pass the recommendation is narrower, and it resolves the neuronal confound by **avoiding it rather than correcting it**. See `recommended_plan.png`.

**Weeks 1–3 · CCLE premise test → GATE A.** ~900 cell lines with metabolome and quantitative histone PTMs. Does acetyl-CoA-related metabolite abundance predict histone acetylation? Roughly ten times CPTAC's sample size, zero neurons, no deconvolution, downloadable today. A null here kills the premise in three weeks at no cost — which is the single most valuable property of any first experiment.

**Weeks 3–9 · CPTAC GBM, discovery then confirmation → GATE B.** Acetylome n=111 with metabolome n=83, then the independent n=118/85 cohort. Three PTM fractions under one BH correction; *TP53*×*IDH* as the design; citrate as the shared-node test. Adjust for tumour purity and also stratify by it (§5a). This is the thesis result.

**Weeks 7–10 · Ivy GAP anatomical gradient, transcriptome only.** n=41, the seven anatomic structures. Acetyl-supply gene signatures from leading edge to core. Real human glioma, real anatomy, available now — no metabolites, so it is labelled a prediction. This is the honest, cheap version of the spatial arm and it needs no deconvolution of a metabolite signal.

**Weeks 10–13 · Write-up.**

**Deferred, explicitly:** MALDI collaboration and de novo lipogenesis imaging (depends on data that does not exist publicly); the SBS1 mutation arm (high risk, known trap, §3); redox/NADPH as a primary axis (retained as a bulk-only secondary analysis using CPTAC's GSH/GSSG).

**Consequence for §5a.** On this path only **S0** (does a tumour-intrinsic NAA component exist in glioma — worth one day because it determines whether the MRS bridge is viable at all), **S5** (the neuron-free CCLE test, here promoted from validation to the opening experiment) and **S7** (purity) are actually executed. S1/S2 — the NNLS decomposition and its controls — are specified and ready but only run if spatial metabolite data is obtained. S3 is adopted as a standing design choice. S4 and S6 wait.

---

## 5a. Controlling the neuronal confound on NAA (the spatial arm's central problem)

§0c names this as the largest threat to the spatial arm. Full strategy in `neuron_confound_strategy.csv`; the essentials follow.

**First, the premise is not as bad as stated.** "NAA is purely neuronal" is false. Tumour cells express *NAT8L* and make NAA: high tumoral NAA and *NAT8L* predict worse overall survival across ovarian, melanoma, renal, breast, colon and uterine cancers, and *NAT8L* silencing sharply reduces cancer-cell viability (`PMID 26819345`); tumour-derived NAA has since been shown to impair immunological synapse formation (`PMID 38821061`). So a tumour-intrinsic component exists in principle. It has not been established **in glioma**, where the neuronal background is far larger than in any of those tissues — so step S0 is to test exactly that in glioma scRNA-seq before building on NAA at all. One day of work, and it decides everything downstream.

**Second, the statistical framing matters more than the choice of covariate.** Do **not** regress NAA on neuron fraction and tumour fraction side by side: cell-type fractions are compositional and sum to one, so the model is rank-deficient and no coefficient means "the tumour effect". Instead **decompose**: with cell2location per-spot abundances *f*<sub>sk</sub>, fit

> NAA<sub>s</sub> = Σ<sub>k</sub> *f*<sub>sk</sub> · β<sub>k</sub>  (non-negative least squares)

and take **β<sub>tumour</sub>** — NAA per unit tumour cell — as the estimand, refitting per Ivy GAP region to get the spatial contrast. Pre-specify the controls: β<sub>neuron</sub> must come out large and NAA must track an independent neuronal marker (positive control that the deconvolution works); a metabolite with no cell-type preference must decompose to roughly equal β across types (specificity). **If β<sub>tumour</sub> ≈ 0 with a tight interval, NAA carries no tumour information in glioma — report that as a finding**, since it would also mean clinical MRS NAA cannot be read metabolically.

**Third, two design changes reduce the exposure rather than correcting it.**
- **Promote citrate to the primary spatial readout, demote NAA to secondary.** Every cell makes citrate; it is not neuron-restricted. The upstream handle is structurally safer than the downstream one.
- **Add de novo lipogenesis as a tumour-*enriched* acetyl sink.** Neurons perform little de novo fatty-acid synthesis; glioma cells do it avidly (61 records on DNL/*FASN* in glioma), and MALDI images lipids exceptionally well (36 records on MSI lipids in glioma). This **inverts** the confound — the acetyl sink being measured is biased towards tumour instead of towards neurons. Probably the single most effective fix available.

**Fourth, settle the mechanism where there are no neurons at all.** CCLE (~900 lines with metabolome and histone PTMs) and GBM organoids contain zero neurons. Establishing acetyl-supply → acetylation there reduces the tissue arm's job to showing that the supply gradient exists — a much weaker claim to defend.

**In the bulk arm** the same problem appears as tumour purity (121 records). Estimate purity, include it as a covariate, **and** test within purity strata, since covariate adjustment alone misses a non-linear purity effect.

---

## 5b. Clinical rationale — what this could matter for, and what it cannot

This is a retrospective, correlative, in-silico study. It cannot establish causation and will not produce a decision-ready biomarker. Within that ceiling, four links to clinical practice are real and checkable.

**1. The spatial readout already exists in living patients.** NAA is measured non-invasively by magnetic resonance spectroscopy — 219 PubMed records pair MRS/NAA with glioma, and 89 pair NAA with glioma margins or infiltration. 2-HG MRS is further along still: 114 records and **19 registered trials**. So if NAA tracks acetyl supply after correction for neuronal content, an existing clinical scan acquires a molecular interpretation. Nothing else in this project crosses into the clinic so directly, and it is the main reason the acetylation pivot (§0c) matters beyond convenience.

**2. The drugs exist; the targeting logic does not.** HDAC inhibitors have 534 glioma papers and 25 trials (valproate phase 2 completed, vorinostat combinations, quisinostat currently phase 0) and have not delivered. One explanation nobody has tested is **regional substrate supply** — a drug that manipulates acetylation can only act where the acetyl supply permits. A map of acetyl availability along the leading-edge-to-core axis is a direct test of that. ACLY is an established cancer target (453 records); ACSS2 has exactly one registered trial (`NCT04990739`, MTB-9655, phase 1, status unknown), so the upstream arm is druggable but barely explored.

**3. IDH inhibition is now in routine use and makes a testable prediction here.** Vorasidenib has 15 registered trials including real-world cohorts. If citrate/isocitrate is genuinely the shared node (§0c), then inhibiting IDH should perturb acetyl supply as a predictable consequence — a falsifiable prediction about a drug already in patients.

**4. The anatomical axis is the recurrence axis.** Ivy GAP's structures run leading edge → infiltrating → cellular tumour. Glioma recurs from infiltrating cells left behind at the margin. Any metabolic property that distinguishes the margin is a candidate for guiding resection extent or a radiation boost volume.

**What this cannot do.** It cannot support any treatment decision. The key cohort is n≈83. And the clinical bridge inherits the project's own worst confound: MRS NAA is conventionally read as a measure of neuronal loss, which is exactly the confound that threatens the NAA arm (§0c). Separating "fewer neurons" from "less acetyl supply" is the whole difficulty, in the research setting and in the clinic alike. Frame outputs as hypotheses and candidate readouts requiring prospective validation.

---

## 6. Honest limits — state these in the paper

1. **You cannot show that a metabolite induces a *TP53* mutation.** The attainable claim is an association between metabolic state and the *mutational process* that generates *TP53* hotspot mutations, with an explicit note that cross-sectional data cannot establish direction.
2. **No public spatial metabolomics of human glioma at scale** (one METASPACE dataset). The spatial metabolite layer is inferred from transcriptomes and calibrated against bulk measurements — say so, do not call it spatial metabolomics.
3. ~~**PTMs are inferred, never measured.**~~ **Corrected.** CPTAC GBM provides measured lysine acetylation and measured metabolites on the same ~83 tumours, with an independent ~85-tumour replication cohort (§0b Reason 1). The residual limitation is narrower and site-level: whether TP53's own acetyl-lysines are detected in that acetylome is unknown until you check, and is unlikely. If they are not, WP2a measures *global and histone* acetylation as a function of the metabolome and infers the p53 step — a weaker claim than site-level p53 acetylation, but far stronger than a pure transcriptome inference. State which of the two you ended up with.
4. **The *TP53*–*IDH* collinearity (OR 5.7) is a property of glioma biology, not a fixable artefact.** Cohort choice mitigates it; it does not remove it.
5. **SM-Scope is unavailable** until at least Feb 2027. MEFISTO + MOFA+ is the substitute, and it is not equivalent — SM-Scope's stated advantage is positioning metabolomics as the *central* modality.

---

## 7. Week 1 actions

**Do this one first.** Download all three CPTAC GBM PTM site tables (`PDC000245` acetylome, `PDC000205` phosphoproteome, `PDC000454` glycoproteome) and search each for TP53 modified peptides — acetyl-lysines (K120, K164, K320, K370–K382), the canonical phospho-serines (S15, S20, S46, S392), and any O-linked site. It is a day of work and it determines whether your primary aim is *measured at the site level*, *measured globally*, or *inferred* — and, now, **which modification** it is measured on. Everything downstream branches on the answer. Do not privilege the acetylome in this check.

Then:

1. In the same CPTAC data, build the NADPH/GSH redox axis (GSH/GSSG, *ME1*/*ME2*/*IDH1* protein) and regress p53 output on it. This is the arm that sits in your own references and unifies WP2 with WP4 (§0a) — run it before the PTM arms, not after.
2. Positive control for the acetylation arm specifically: do acetyl-CoA-related metabolites predict *histone* acetylation? A null here kills that arm in week 2 for almost no cost (§0b Reason 2).
2. Download ST005093 + ST005089 and count confidently annotated metabolites — this gates WP1.
3. Read in full: Ravi et al. and the bioRxiv 2025 grades 2–4 spatial multi-omics (closest prior work), **plus PMID 25799988 (p53-3KR mouse) and PMID 33577785 (CPTAC GBM)**. The last two are not competitors — they are the papers that set your readout and supply your data.
4. Email the Alexandrov lab (EMBL Heidelberg) for the SM-Scope preprint and code.
5. Decide (a) vs (c) as primary aim. My recommendation: **(c)**, and it is now a stronger recommendation than when I first made it — (c) is the only one of the three with measured human data behind it.
