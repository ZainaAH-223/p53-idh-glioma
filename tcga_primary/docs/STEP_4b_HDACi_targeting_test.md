### Step 4b — Does low canonical p53 output predict HDAC-inhibitor sensitivity?

*Owner: Asma (CCLE/DepMap track). Runs after Step 4. Pre-specified before any
drug-response file is opened.*

#### Why this step exists

The project's clinical argument includes a claim that the IDH finding gives a
targeting rule for HDAC inhibitors — a drug class with roughly 25 glioma trials
and no delivered benefit. As written, that claim is not supported by anything we
have measured, for two reasons.

First, we have shown a pattern *consistent with* reduced acetylation-dependent
p53 function; we have not shown that low acetylation causes it. Second, a
competing explanation is better evidenced in our own data: *CDKN1A*, *BBC3* and
*GADD45A* are hypermethylated in IDH-mutant tumours. The two explanations imply
different drugs — an HDAC inhibitor if the targets are quiet because p53 is not
acetylated, a demethylating agent if their promoters are closed. Nothing we have
distinguishes them.

This step tests the HDAC-inhibitor half directly, in cell lines, where drug
response is actually measured. It is designed to **retire the claim** if it fails.

#### The question

> Across cancer cell lines, does a **low canonical (acetylation-dependent) p53
> output score** predict **greater sensitivity to HDAC inhibitors**?

Note what this deliberately does not ask. It does not stratify by IDH status.
IDH-mutant lines are rare in CCLE and an IDH-stratified version would be badly
underpowered; running it would produce a number that cannot be interpreted in
either direction. IDH is the motivation for this step, not a variable in it.

#### Data

| Role | Source |
|---|---|
| Drug sensitivity (outcome) | DepMap drug-response data (PRISM repurposing and/or GDSC), restricted to HDAC inhibitors — at minimum vorinostat, panobinostat, entinostat; record every HDACi found and the exact release |
| Expression (predictor) | CCLE / DepMap RNA-seq, for the p53 output modules |
| *TP53* mutation status (mandatory covariate) | DepMap mutation file |
| Lineage, growth rate (covariates) | DepMap sample info |

#### Variables

**Predictor — canonical p53 output score.** Mean z-score of *CDKN1A*, *MDM2*,
*BAX*, *BBC3*, *PMAIP1*, *GADD45A*: the same acetylation-dependent module used
throughout the project, unchanged.

**Specificity partner — metabolic p53 output score.** The acetylation-independent
module. Tested identically. If both modules predict sensitivity equally, the
signal is general p53 pathway activity, not the acetylation-dependent arm, and
the targeting argument does not follow.

**Outcome.** Sensitivity to each HDAC inhibitor separately (AUC or IC50 as the
release provides, direction recorded explicitly). Marks are not pooled into one
"HDACi sensitivity" value before modelling.

**Negative-control drugs.** Three to five non-epigenetic cytotoxics present in
the same release, chosen by name before modelling. If canonical p53 output
predicts sensitivity to everything equally, it is measuring general drug
sensitivity or growth rate, not an HDAC-specific effect.

#### The two analytic traps, and how they are handled

**1. *TP53* mutation status is the dominant confound.** A *TP53*-mutant line has
low canonical output trivially, because its p53 is broken. Without handling this,
the analysis silently becomes "are *TP53*-mutant lines more HDACi-sensitive" —
a different and already-studied question.

*Handling:* the primary analysis is **restricted to *TP53*-wild-type lines**, so
variation in canonical output reflects pathway state rather than genotype. A
secondary analysis includes all lines with *TP53* status as a covariate, reported
alongside. Both n values are stated.

**2. Lineage.** Step 1 demonstrated in these exact files that cross-lineage
associations are driven by tissue of origin. Lineage is a mandatory covariate
here and the unadjusted result is descriptive only, never the headline.

#### Model

```
drug_sensitivity ~ p53_output_score + TP53_status + lineage + growth_rate
```

OLS with HC3 robust standard errors. One Benjamini–Hochberg correction across
**all** tests at once: both p53 modules × all HDAC inhibitors × all
negative-control drugs.

#### Gate

- **D1 — Signal.** At least one HDAC inhibitor is associated with canonical p53
  output at BH q < 0.05 in *TP53*-wild-type lines, lineage-adjusted.
- **D2 — Direction.** Lower canonical output predicts **greater** sensitivity.
  The opposite direction does not pass and would argue against the hypothesis.
- **D3 — Module specificity.** The canonical module's effect exceeds the
  metabolic module's. Equal effects mean general p53 activity, not the
  acetylation-dependent arm.
- **D4 — Drug specificity.** The effect on HDAC inhibitors exceeds the effect on
  the negative-control cytotoxics.

| Outcome | Action |
|---|---|
| D1–D4 pass | The HDAC-inhibitor targeting argument has supporting evidence and may be stated, as a cell-line result |
| D1 passes, D3 or D4 fails | Signal is general p53 activity or general drug sensitivity. **Retire the targeting claim**; report what it actually was |
| D1 fails | No evidence. **Remove the HDAC-inhibitor targeting argument from the project's clinical rationale** and say so in the limitations |

#### Claim limit

Whatever the result, this is cell lines and a correlation between a transcript
score and a drug response. It does not establish that HDAC inhibitors restore
p53 acetylation, and it says nothing about patients. A pass means the targeting
hypothesis is worth stating and testing further; it does not make it a biomarker.

#### Deliverable

Model table across all drugs and both modules, an effect-size plot with the
negative-control drugs shown alongside the HDAC inhibitors, the *TP53*-wild-type
sample count, and a one-line verdict on whether the targeting claim survives.

#### Effort

About one day. No new access required — DepMap drug-response files are open and
the p53 modules are already defined.
