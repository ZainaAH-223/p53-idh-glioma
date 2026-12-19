# Selective loss of acetylation-dependent p53 output in IDH-mutant glioma

A four-part, entirely in-silico study. No wet-lab work. Everything here runs on
a laptop from public data.

---

## The claim

> IDH-mutant gliomas lose the **acetylation-dependent** half of p53's
> transcriptional output while keeping the **acetylation-independent** half —
> and this happens in ***TP53*-wild-type** tumours, which current practice
> classifies as "p53 normal".

### Why the split is not arbitrary

The two modules come from mouse genetics published years before this analysis
(Li et al., *Nature* 2015, the p53-3KR mouse, PMID 25799988). That mouse has
p53 that works normally except that three lysines cannot be acetylated. It
**loses** cell-cycle arrest, senescence and apoptosis, and **fully retains**
the metabolic arm including *SLC7A11* repression and ferroptosis.

| Module | Genes | In the 3KR mouse |
|---|---|---|
| **Canonical** (acetylation-dependent) | *CDKN1A, MDM2, BAX, BBC3, PMAIP1, GADD45A* | **lost** |
| **Metabolic** (acetylation-independent) | *SLC7A11, TIGAR/C12orf5, GLS2, SESN1, SESN2* | **retained** |

Because the modules were defined in advance from independent literature, a
result that falls on the predicted split is a prediction confirmed, not a
pattern found by looking. That is the whole scientific weight of this project.

### Read this paper before you start

**"Oncogenic IDH1mut drives robust loss of histone acetylation and increases
chromatin heterogeneity"** (*PNAS* 2025). It reports that mutant IDH1 *causes*
loss of histone acetylation. That is the mechanistic step this project
otherwise has to assume, demonstrated experimentally by someone else. It makes
the acetylation interpretation substantially more defensible — and it is also
the closest prior work, so you need to know exactly what it does and does not
claim before you write anything.

---

## What this project can and cannot conclude

**Can:** that IDH-mutant gliomas show a selective transcriptional deficit
matching the signature of impaired p53 acetylation; whether it replicates
across independent cohorts; whether perturbing IDH moves it; whether it
relates to outcome or to drug sensitivity.

**Cannot:** that p53 acetylation is reduced. Nobody can measure it here — a
search of 13,556 acetylation sites across 99 CPTAC glioblastomas found **zero
TP53 sites**, and the same came back from 573,239 PSM rows. Every statement
about acetylation is an inference from which genes moved.

**The methylation question — addressed, not conceded.** *IDH* mutation travels
with the glioma CpG-island methylator phenotype, and *CDKN1A*, *BBC3* and
*GADD45A* are hypermethylated in IDH-mutant tumours. An earlier version of this
plan treated that as an unresolvable confound. It is not, and the framing was
wrong: methylation sits **downstream of IDH** (IDH → 2-HG → TET inhibition →
methylation), so it is a **mediator, not a confounder**. Part 1b tests which
downstream route IDH uses. See Part 1b.

---

## Install

```bash
pip install pandas numpy scipy statsmodels matplotlib
pip install lifelines          # Part 4 only; it falls back without it
python3 p53_glioma_pipeline.py selftest --outdir selftest_out
```

The self-test runs every part on synthetic data with a **known planted effect**
and a **known planted null**. It takes under a minute and needs no downloads.
Before trusting any real result, confirm it prints:

```
part1  on TRUE effect  -> VERDICT: PASS
part1  on NULL         -> VERDICT: FAIL
part1b on planted ROUTE A -> ROUTE A SURVIVES
part1b on planted ROUTE B -> ROUTE B
part3  on TRUE effect  -> VERDICT: PASS
```

If the null passes, or Part 1b cannot tell the two planted routes apart,
something is wrong and you should not proceed.

---

# PART 1 — the primary study

**Question.** In *TP53*-wild-type glioma, is the canonical p53 module lower in
IDH-mutant tumours, **more so than** the metabolic module?

### Data

**Discovery — TCGA pan-glioma (GBMLGG), about 1,100 tumours.** The largest
glioma cohort with expression, mutations and clinical data together, and it
spans grades 2–4 so there are enough IDH-mutant cases.

Download from the cBioPortal datahub:
`https://cbioportal-datahub.s3.amazonaws.com/lgggbm_tcga_pub.tar.gz` (~400 MB).
Untar it and you need three files from inside:

| Role | File (names vary slightly by release) |
|---|---|
| expression | `data_mrna_seq_v2_rsem.txt` or `data_RNA_Seq_v2_expression_median.txt` |
| mutations | `data_mutations.txt` (MAF format) |
| clinical | `data_clinical_patient.txt` |

Alternatively use the cBioPortal web interface for `lgggbm_tcga_pub` and
export the same three tables. The script auto-detects orientation, delimiter
and identifier format, so exact filenames do not matter.

**Replication 1 — CPTAC GBM, 99 tumours.** From LinkedOmics, no login:
`https://www.linkedomics.org/data_download/CPTAC-GBM/` — take the RNA-seq file
plus the mutation and clinical files. You already hold the acetylome, proteome
and clinical files from this page. Smaller and IDH-mutant-poor, so expect it to
be underpowered; it is a direction check, not a second discovery cohort.

**Replication 2 — GLASS, via Synapse** (`synapse.org/glass`; you have access).
You need the clinical table, the somatic variant table, the sample/aliquot
table with timepoints, and the expression matrix. **Expression exists only for
a subset of cases.** Before anything else, compute the number that decides
whether this replication is possible at all: patients with expression **and**
known *TP53* status **and** known *IDH* status. If that is under about 150, say
so and treat GLASS as descriptive.

### Run

```bash
python3 p53_glioma_pipeline.py part1 \
    --expression  lgggbm_tcga_pub/data_mrna_seq_v2_rsem.txt \
    --mutations   lgggbm_tcga_pub/data_mutations.txt \
    --clinical    lgggbm_tcga_pub/data_clinical_patient.txt \
    --cohort-name TCGA_GBMLGG \
    --outdir      results/part1_tcga
```

Repeat with the CPTAC and GLASS files, changing `--cohort-name` and `--outdir`.

### What the script does, and the one methodological point that matters

It builds both module scores, restricts to ***TP53*-wild-type tumours** — in a
*TP53*-mutant tumour the output is low because p53 is broken, so the functional
claim only means something where *TP53* is intact — and fits

```
module_score ~ IDH_mut + age + sex + grade + proliferation + neuronal_content
```

**Then it does the test that actually matters.** Observing that the canonical
module is significant and the metabolic one is not **is not evidence that they
differ** (Gelman & Stern 2006 — the difference between significant and
non-significant is not itself significant). The selective-loss claim requires
an explicit comparison, so the script stacks both scores in long format and
fits an **IDH × module interaction** with standard errors clustered by sample.
That interaction term *is* the claim. Gate criterion P1.2 is that term, and it
is the one to quote.

### Gate P1

| | Criterion |
|---|---|
| P1.1 | canonical module lower in IDH-mutant, *TP53*-wild-type, adjusted |
| **P1.2** | **IDH × module interaction negative and significant — the selective-loss claim** |
| P1.3 | effect size \|β\| ≥ 0.20 |
| P1.4 | canonical effect exceeds metabolic effect |

**All four pass in TCGA and direction holds in at least one replication** →
the finding stands and this is the paper.
**P1.1 passes but P1.2 fails** → report a general p53-output difference, *not*
selective loss. This is the most likely partial outcome and the wording matters.
**P1.1 fails** → the headline result does not replicate; report that.

### Time: 2–3 days (1 day TCGA, 1–2 days the replications)

### Impact if it holds

This is the part with real reach. It would mean **"*TP53* wild-type" does not
mean "p53 functional"** — that a tumour with an intact *TP53* gene can be
missing half of p53's program, with the arrest-and-apoptosis half specifically
gone. Trials and classifications that stratify glioma by *TP53* mutation status
would be mixing functionally p53-deficient tumours into the wild-type arm.

Realistically: a solid paper in a good cancer-biology or neuro-oncology
journal, and a stratification variable other groups can test. It does not
change practice on its own.

---

# PART 1b — which route does IDH use?

**Run this immediately after Part 1, on the same download.** If Part 1 passes,
this is the first question anyone will ask.

## The framing, which matters more than the analysis

IDH mutation produces 2-hydroxyglutarate. 2-HG inhibits the TET enzymes. TET
inhibition produces the methylator phenotype. So methylation is **downstream of
IDH, on the causal path** — a mediator, not a confounder.

That means the question is **not** "IDH or methylation". Both routes start from
the same mutation:

| | Route |
|---|---|
| **A** | IDH → 2-HG → altered acetylation → p53 cannot be acetylated → canonical targets quiet |
| **B** | IDH → 2-HG → TET inhibition → canonical promoters methylated and closed → canonical targets quiet |

It also means **"adjust for methylation and see if IDH survives" is the wrong
analysis.** If Route B is true, adjusting away the mediator makes the real
effect vanish and you would wrongly conclude there was nothing there. That is
probably what went wrong in the preliminary attempt.

## TEST 1 — the decisive one: IDH held constant, methylation varying

Some IDH-mutant gliomas have an attenuated methylator phenotype. The Ceccarelli
2016 TCGA pan-glioma paper — the same `lgggbm_tcga_pub` cohort Part 1 uses —
classifies tumours as **G-CIMP-high** and **G-CIMP-low**.

Comparing those two groups holds IDH mutation constant while methylation
varies, which is as close to an experiment as public data allows.

- deficit present in **both** → methylation is **not required** → Route A lives
- deficit only in **G-CIMP-high** → methylation carries it → **Route B**

**You need the subtype labels.** They are in the cohort's
`data_clinical_sample.txt`, or in the Ceccarelli 2016 supplementary tables.
Any table with a sample column and a G-CIMP column works; the script
auto-detects the column and you can override with `--subtype-column`.

**Check the group size first.** G-CIMP-low is a small subset. If fewer than
about 10 IDH-mutant, *TP53*-wild-type tumours carry that label, the test is
underpowered — the script warns, and you report the counts rather than a
conclusion.

## TEST 2 — promoter-specific mediation

Formal mediation through the methylation of the canonical genes' own promoters,
using the 450k data.

**The trap that sinks this if you miss it:** in a methylator-phenotype tumour,
methylation at any single promoter is dominated by the tumour's *global*
methylation level. Without adjusting for global methylation, every promoter
simply reproduces IDH status and nothing separates. The script always includes
global methylation as a covariate and says so in the log.

## TEST 3 — mediation through *measured* acetylation (CPTAC only)

You hold the CPTAC acetylome, RNA and IDH status on the same 99 tumours, so
Route A can be tested with acetylation that was actually measured rather than
inferred. Pass `--acetylome`.

**Flag before you use this as support:** your preliminary work found histone
acetylation and p53 output *inversely* related in CPTAC glioma, which is the
opposite of the simple prediction, and it did not reproduce in CCLE. That needs
explaining before it is cited as evidence, not after.

## Run

```bash
python3 p53_glioma_pipeline.py part1b \
    --expression   lgggbm_tcga_pub/data_mrna_seq_v2_rsem.txt \
    --mutations    lgggbm_tcga_pub/data_mutations.txt \
    --clinical     lgggbm_tcga_pub/data_clinical_patient.txt \
    --subtypes     lgggbm_tcga_pub/data_clinical_sample.txt \
    --methylation  TCGA_GBMLGG_methylation_450k.txt \
    --outdir       results/part1b
```

Tests 2 and 3 are skipped cleanly if you omit `--methylation` or `--acetylome`,
so you can run Test 1 alone on day one.

## The limitation that applies to every mediation result here

Mediation analysis **assumes** the mediator sits causally between exposure and
outcome. A variable that is merely a *parallel consequence* of IDH mutation —
which acetylation may well be — will also report apparent mediation.
Cross-sectional data cannot distinguish the two. The script prints this warning
with every mediation estimate, and it belongs in the paper verbatim.

This is why **Test 1 is the primary test and the mediation analyses are
support.** Test 1 does not depend on that assumption.

## Time: 1 day on top of Part 1 (Test 1 is an afternoon; the methylation download is the slow part)

## Impact

This converts the weakest sentence in the write-up from an admission into a
result. Either answer is publishable: if Route A survives, the acetylation
interpretation stands on much firmer ground; if Route B wins, you have
identified the mechanism and the implied drug class changes from HDAC
inhibitors to demethylating agents — which is a more useful finding than a
hedge.

---

# PART 2 — does low canonical output predict HDAC-inhibitor sensitivity?

**Why.** The clinical argument includes a claim that this gives a targeting
rule for HDAC inhibitors — a class with roughly 25 glioma trials and nothing
delivered. That claim is currently unsupported, and a competing explanation
(promoter methylation) points at a *different* drug class. **This part is
designed to retire the claim if it fails.**

### Data — DepMap, all open at `depmap.org/portal/data_page/`

| Role | File |
|---|---|
| expression | `OmicsExpressionProteinCodingGenesTPMLogp1.csv` (~400 MB) |
| mutations | `OmicsSomaticMutations.csv` |
| drug response | PRISM Repurposing — the drug-sensitivity AUC matrix |
| sample info | `Model.csv` (lineage) |

### Run

```bash
python3 p53_glioma_pipeline.py part2 \
    --expression  OmicsExpressionProteinCodingGenesTPMLogp1.csv \
    --mutations   OmicsSomaticMutations.csv \
    --drug        PRISM_Repurposing_AUC.csv \
    --sample-info Model.csv \
    --drug-metric auc \
    --outdir      results/part2
```

**Deliberately not stratified by IDH.** IDH-mutant cell lines are too rare in
CCLE; an IDH-stratified version would be underpowered and uninterpretable. IDH
is the motivation for this part, not a variable in it.

### Gate D

D1 canonical module predicts at least one HDAC inhibitor at q < 0.05 in
*TP53*-wild-type lines · D2 direction is lower output → greater sensitivity ·
D3 canonical effect exceeds metabolic effect · **D4 HDAC-inhibitor effect
exceeds negative-control cytotoxic effect**.

D3 and D4 are what separate a real finding from "p53 activity predicts
sensitivity to everything". If either fails, **remove the HDAC-inhibitor
targeting argument from the clinical rationale.**

### Time: 1 day. Impact: moderate if positive, and genuinely useful if negative — a published reason to stop pursuing a dead targeting idea.

---

# PART 3 — does perturbing IDH move the canonical module specifically?

**Why.** Parts 1 and 4 are correlational. This is the only part with a
perturbation in it, even though the perturbation was done by someone else and
you are reanalysing their data.

### Data — public perturbation series from GEO

**Confirmed to exist:** `GSE105447` — a brain-penetrant mutant IDH1 inhibitor
with in-vivo survival benefit.

**Also worth finding** (you will need to locate the accession from the paper's
data-availability statement): the *Cancer Cell* 2024 study "Mutant IDH
inhibitors induce lineage differentiation in IDH-mutant oligodendroglioma",
which has human treated/untreated transcriptomes — closer to the clinical
setting than any cell line.

**A third design that works just as well:** isogenic cell lines with and
without mutant IDH1 expression. Several exist in GEO. The comparison is
IDHmut vs parental rather than drug vs vehicle, and the script handles either.

Search GEO for: `IDH1 mutant inhibitor glioma RNA-seq`, `IDH1 R132H isogenic
expression`, `AG-120 OR AG-881 OR ivosidenib OR vorasidenib transcriptome`.

You need the processed expression matrix (the supplementary file on the GEO
page, not the raw reads) and a two-column design file:

```
sample      group
GSM1234567  vehicle
GSM1234568  IDHi
```

### Run

```bash
python3 p53_glioma_pipeline.py part3 \
    --expression      GSE105447_processed_counts.txt \
    --design          my_design.tsv \
    --reference-group vehicle \
    --outdir          results/part3_GSE105447
```

### Gate T

T1 canonical module moves at q < 0.05 · T2 group × module interaction
significant · T3 canonical moves more than metabolic.

**Note the direction is not pre-committed.** If IDH mutation suppresses
canonical output, inhibiting IDH should *raise* it. But these series are small
and from single laboratories, so treat a pass as supporting the direction of
Part 1, not as establishing mechanism.

### Time: 2 days — and most of that is finding and curating the series, not running it. Impact: this is the part that makes reviewers believe Part 1, because it is the only causal-direction evidence in the project.

---

# PART 4 — does canonical output relate to outcome within IDH strata?

**The paradox this part exists to confront.** IDH-mutant gliomas show the
canonical deficit, yet patients live far longer. A reviewer will raise this
immediately, so you must address it rather than hope nobody notices.

The resolution is that the question is not "does the deficit predict worse
survival overall" — IDH status would swamp everything. It is whether canonical
output carries **any** outcome information **inside each IDH stratum**, where
that confound is removed.

### Data

Same TCGA download as Part 1; the clinical table already carries overall
survival.

```bash
python3 p53_glioma_pipeline.py part4 \
    --expression lgggbm_tcga_pub/data_mrna_seq_v2_rsem.txt \
    --mutations  lgggbm_tcga_pub/data_mutations.txt \
    --clinical   lgggbm_tcga_pub/data_clinical_patient.txt \
    --outdir     results/part4
```

Cox models adjusted for age, grade and proliferation, run separately inside
IDH-mutant and IDH-wild-type strata, *TP53*-wild-type only. Without `lifelines`
it falls back to a median-split log-rank test, which is unadjusted and labelled
as such in the output.

### Gate S

S1: canonical output associates with survival inside at least one IDH stratum.

**A null here is a real result and should be reported**, because it means the
Part 1 deficit is a biological observation with no demonstrated prognostic
role. Stating that plainly is more useful than leaving the question open.

### Time: 1 day. Impact: modest but it closes the obvious hole in the story.

---

## Total effort and sequencing

| Stage | Working days |
|---|---|
| Setup, downloads, self-test | 0.5 |
| **Part 1 — TCGA discovery** | 1 |
| **Part 1b — which route** (same download; Test 1 is an afternoon) | 1 |
| **Part 1 — CPTAC + GLASS replication** | 2 |
| Part 4 (same files again — nearly free) | 1 |
| Part 2 (DepMap) | 1 |
| Part 3 (GEO curation is the slow step) | 2 |
| Figures, tables, write-up | 5 |
| **Total** | **~13.5 working days, call it 3 calendar weeks** |

**Order matters.** Do Part 1 on TCGA first and stop there if P1.1 fails —
everything downstream is motivated by it. Then Part 1b immediately, on the same
files, because it is the first question any reviewer will ask and the answer
changes how Part 1 is worded. Part 4 next, since it reuses the identical
download. Parts 2 and 3 are independent of each other and of everything above,
so they can run in parallel between two people.

---

## Honest assessment of impact

**The realistic best case** is a well-controlled correlative study showing a
specific, pre-predicted transcriptional signature in a large glioma cohort,
replicated once, with a supporting perturbation reanalysis — plus two or three
clean negative results. That is a good paper and a hypothesis other groups can
test. It is not a practice-changing finding and should not be written as one.

**The most likely partial outcome** is that P1.1 passes and P1.2 is borderline:
p53 output is lower in IDH-mutant tumours but the selectivity is not
statistically established. If that happens the honest claim is much weaker, and
the difference between the two wordings is the difference between a paper that
survives review and one that does not.

**What would make it genuinely important**, and it is outside this plan: direct
measurement of p53 acetylation in glioma tissue by a targeted assay, and an
experiment perturbing acetyl supply while reading p53 site occupancy. That is
wet-lab work. This project's job is to make the case that it is worth doing.

**The nulls are an asset, not an embarrassment.** No detectable p53 acetyl
sites in two large human acetylomes; acetyl-precursor metabolites not
predicting histone acetylation across 891 cell lines once lineage is removed;
and whatever Parts 2 and 4 return. Each saves other groups months. Report them
as findings with their own section, not as limitations buried at the end.

---

## Output files

Every part writes to its `--outdir`:

```
partN_results.csv    every model: effect, robust SE, p, BH-corrected q
partN_gate.json      the gate verdict, machine-readable
partN_figure.png     the figure for that part
partN_log.txt        the full run log, including every decision the script made
```

`part1_sample_scores.csv` also carries the per-tumour module scores, so you can
plot or re-analyse them without re-running anything.
