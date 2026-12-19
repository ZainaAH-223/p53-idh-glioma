# Does IDH mutation selectively weaken the acetylation-dependent arm of p53 in glioma?

Complete code for the CBIO7102 final project (Zaina Alhemeiri & Asma Khalil, MBZUAI).

Everything here is analysis and figure code. Large input datasets are **not** included —
see [Data inputs](#data-inputs) for where each came from.

---

## The question in one paragraph

The p53-3KR mouse (Li et al., 2012) cannot be acetylated at three lysines and loses its
**canonical** programme — arrest, apoptosis, senescence — while keeping its **metabolic**
programme, through which it still suppresses tumours via ferroptosis (Jiang et al., 2015).
Radiotherapy and temozolomide act through the canonical arm. So if IDH mutation, which
remodels the glioma epigenome, selectively damps that arm, it would bear on how therapy is
allocated. We pre-registered an eleven-gene two-arm contract and tested it in TCGA, CPTAC
and GLASS.

**Answer:** the canonical arm is reproducibly lower in IDH-mutant glioma, but the
*selectivity* does not survive adjustment for tumour composition, and the gene-level
pattern does not match the 3KR prediction. See `results/`.

---

## Layout

```
contract/        the locked gene sets and pre-specification (do not edit)
pipeline/        original multi-part pipeline — Track A, Track B, Step 1, survival
analysis_v2/     the v2 contract analyses and the post hoc sensitivity work
presentation/    figure and slide generators
results/         run logs and result notes, as produced
docs/            plans, READMEs and working notes carried through the project
data/            one small input table (the rest are external, see below)
```

---

## contract/ — the pre-registered analysis

| File | What it is |
|---|---|
| `gene_sets_v2.json` | The locked gene sets. SHA-256 of the canonical JSON (`indent=2, sort_keys=True`) = **`51d6d7c4d5b6`**. Every script prints this and fails loudly if it disagrees. |
| `ANALYSIS_CONTRACT_v2.md` | The contract: arms, covariates, model, gate criteria, and the rule that any change needs a v3 with a new hash agreed by both analysts. |
| `GATE_B_prespecification.md` | Gate B criteria, written before the analysis ran. |

The gene lists were **not** altered to improve any result. Do not edit them; make a v3 instead.

---

## pipeline/ — the original multi-part pipeline

These are subcommand-driven. `python <script>.py selftest` runs the built-in checks.

| File | Subcommands | What it does |
|---|---|---|
| `p53_glioma_pipeline.py` | `part1 part1b part2 part3 part4 selftest` | The master pipeline covering all parts. |
| `track_a_tumour_cohorts.py` | `part1 part1b part4 pergene selftest` | Track A — tumour-cohort module scoring and per-gene effects. |
| `track_b_models.py` / `track_b_models_v2.py` | `replicate mediation part2 part3 selftest` | Track B — replication, the CPTAC acetylation mediation, and the contract models. v2 is the version that prints the `51d6d7c4d5b6` hash. |
| `step1_ccle_premise.py` | — | Step 1: the CCLE premise check (metabolomics × chromatin profiling). `--synthetic` runs it on simulated data. |
| `slc7a11_survival.py` | — | Part 4: SLC7A11 survival within IDH strata. |
| `prefilter_methylation.py` | — | Reduces the 450k methylation matrix to contract-gene probes before anything else touches it. |
| `_extract.py` | — | Refreshes `_parts.json` from the live pipeline. **Run this after editing the pipeline** — the track scripts are assembled from that cache, so editing the pipeline alone changes nothing. |

---

## analysis_v2/ — the contract analyses

Run in this order. All paths below are examples; every script takes explicit arguments.

**1. The main model** — items 1, 2 and 4 of the contract plus the pre-specified sensitivities.

```bash
python analysis_v2/run_tcga_v2.py \
  --genes contract/gene_sets_v2.json \
  --expression TCGA.GBMLGG.sampleMap_HiSeqV2 \
  --mutations  lgggbm_tcga_pub/data_mutations.txt \
  --clinical   lgggbm_tcga_pub/data_clinical_patient.txt \
  --samples    lgggbm_tcga_pub/data_clinical_sample.txt \
  --sensitivities --survival --outdir out/tcga_v2
```

`--samples` is required whenever grade is in the model. Primary tumours (`-01`) are filtered
before patient stems are trimmed, and patients absent from the MAF are treated as having
**no mutation data**, not as TP53-wild-type — an earlier version of this got that wrong and
inflated the groups to 459.

**2. Genome-wide GSEA** — the unbiased check on whether the canonical set is distinguishable
from a random one.

```bash
python analysis_v2/analyze_gsea_idh_tp53wt_v2.py \
  --expression TCGA.GBMLGG.sampleMap_HiSeqV2 \
  --table data/tcga_p53_idh_table_with_clinical.csv \
  --genes contract/gene_sets_v2.json \
  --gmt resources/h.all.v7.0.symbols.gmt \
  --permutations 5000 --outdir out/gsea
```

`--gmt` falls back to the Enrichr library of that name if the local file is absent.
The v1 script is kept as `analyze_gsea_idh_tp53wt_v1_superseded.py` — it matched sample IDs
with `i in R.columns`, so dots-vs-dashes and the `-01` suffix gave zero overlap and a
singular matrix. v2 normalises patient stems on both sides and reports the overlap loudly.

**3. Covariate ladder** — is the result an artefact of the covariate set? (It is not; it is
strongest unadjusted.)

```bash
python analysis_v2/covariate_ladder.py --genes contract/gene_sets_v2.json \
  --expression ... --mutations ... --clinical ... --samples ... --outdir out/ladder
```

Adds covariate blocks cumulatively, leaves each out in turn, and reports per-gene
unadjusted-vs-contract effects with a verdict (`robust`, `CREATED by adjustment`,
`hidden by adjustment`, `absent either way`).

**4. SLC7A11 against normal brain** — GTEx vs TCGA on the Xena TOIL recompute.

```bash
python analysis_v2/slc7a11_vs_normal_brain.py --genes contract/gene_sets_v2.json \
  --mutations ... --samples ... --gene SLC7A11 --outdir out/xena
```

Queries `TcgaTargetGtex_RSEM_Hugo_norm_count` and `TcgaTargetGTEX_phenotype.txt` over the
xenaPython API, so it needs network access. Phenotype fields come back as a mix of integer
codes and bare strings — the decoder handles each value individually.

**5. Pipeline check** — HiSeqV2 vs TOIL for the same patients, to rule out a pipeline
artefact. (It did: r = 0.997.)

```bash
python analysis_v2/slc7a11_pipeline_check.py --expression ... --genes ... --gene SLC7A11 --outdir out/check
```

**6. Figures** — `make_figures.py` writes `fig1_per_gene.png` and `fig2_sign_flip.png` from
the values in `tcga_v2_log.txt`.

---

## presentation/ — figures and slides

| File | Output |
|---|---|
| `style.py` | Shared palette and page scaffold. Imported by the three `build_*` scripts. |
| `build_gsea_slide.py` | The hallmark GSEA panel. |
| `build_pergene_slide.py` | The per-gene forest plot across both arms. |
| `build_conclusion_slide.py` | The revised conclusion slide. |
| `added_slides_pptx.js` | The three slides above as an editable `.pptx`. |
| `background_slides_pptx.js` | The four reworked background slides as an editable `.pptx`. |

The Python scripts write HTML; render with:

```bash
python presentation/build_gsea_slide.py
google-chrome --headless --disable-gpu --no-sandbox --hide-scrollbars \
  --force-device-scale-factor=2 --window-size=1920,1080 \
  --screenshot=gsea_slide.png gsea_slide.html
```

The two `.js` files need `pptxgenjs` (`npm install pptxgenjs`). **They import `apply_theme.js`
by absolute path from the environment they were written in** — fix that path before running
them elsewhere, or comment out the `applyTheme` call and accept Office's stock theme colours.

---

## results/

Run logs and notes exactly as produced, not rewritten.

| File | Holds |
|---|---|
| `Notes_TCGA.md` | The main contract run: canonical −0.342, metabolic −0.030, selectivity −0.311 (p = 3.3 × 10⁻⁵), plus subtypes and the pre-specified sensitivities. |
| `Notes_TCGA_covariate_ladder.md` | The ladder: unadjusted contrast −0.577 (p = 7.1 × 10⁻²⁸), significant at every rung, and the full per-gene table. |
| `Notes_GSEA.md` | Hallmark GSEA: canonical set NES −1.01 (q = 0.477) against interferon-γ −2.47, EMT −2.46, IL6/JAK/STAT3 −2.27, hypoxia −1.64. |
| `Notes_Xena_SLC7A11.md` | GTEx normal brain 10.571 vs IDH-mutant 10.995 vs IDH-wild-type 10.997 — both tumour groups equally elevated. |

There is no `Notes_GLASS.md` on this side; the GLASS replication was run by Zaina.

---

## Data inputs

Not included — too large, and all publicly available.

| Dataset | Source | Used by |
|---|---|---|
| `TCGA.GBMLGG.sampleMap_HiSeqV2` | UCSC Xena, TCGA GBM-LGG cohort | every TCGA script |
| `lgggbm_tcga_pub` (mutations, clinical, sample) | cBioPortal study `lgggbm_tcga_pub` | every TCGA script |
| `h.all.v7.0.symbols.gmt` | MSigDB hallmark collection v7.0 | GSEA |
| `TcgaTargetGtex_RSEM_Hugo_norm_count`, `TcgaTargetGTEX_phenotype.txt` | UCSC Xena TOIL recompute | normal-brain and pipeline checks |
| CPTAC GBM proteome / acetylome / clinical | LinkedOmics, CPTAC-3 GBM | Track B mediation |
| GLASS | Synapse | GLASS replication (Zaina) |
| CCLE metabolomics and global chromatin profiling | DepMap / CCLE | Step 1 premise check |

`data/tcga_p53_idh_table_with_clinical.csv` is included because it is small and the GSEA
script takes it directly.

cBioPortal clinical files carry four comment lines before the header; the scripts skip them.

---

## Environment

```bash
pip install -r requirements.txt
```

Python 3.10+. `slc7a11_vs_normal_brain.py` and `slc7a11_pipeline_check.py` additionally need
`xenaPython` and network access. The slide generators need headless Chrome; the `.js` files
need Node with `pptxgenjs`.

On macOS with a python.org build, the Xena scripts fail with `CERTIFICATE_VERIFY_FAILED`
until you run `/Applications/Python 3.13/Install Certificates.command` once.

---

## Two things to know before re-running

**The contract hash is of canonical JSON, not of the file bytes.** Reformatting
`gene_sets_v2.json` — different indentation, reordered keys — leaves the hash at
`51d6d7c4d5b6`. Editing a gene changes it, and every script then refuses to run.

**TIGAR is `C12orf5` in the HiSeqV2 index.** Gene symbols are uppercased at lookup and there
is a TIGAR/C12ORF5 dedup guard. Without it TIGAR is silently dropped and the metabolic arm
scores on four genes instead of five.
