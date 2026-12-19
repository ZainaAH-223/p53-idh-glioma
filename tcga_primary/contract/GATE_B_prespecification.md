# Gate B — pre-specification for Step 2 (CPTAC glioblastoma)

**Written 5 October 2026, before any CPTAC file has been downloaded, opened or
inspected.** Nothing below may be revised once data has been seen. If a criterion
turns out to be unmeasurable, that is recorded as "not testable", never replaced
with a different criterion.

---

## 1. What changed, and what is being asked now

Step 1 tested ~891 cancer cell lines and found that steady-state levels of
acetyl-CoA precursor metabolites do **not** predict global histone acetylation
once tissue of origin is accounted for (1 significant result in 333 tests, and it
was a negative control). The original hypothesis is therefore no longer supported
going in.

Step 2 is consequently **not** a confirmation of Step 1's hypothesis. It is a
different question:

> Cultured cells are bathed in uniform rich medium, which removes most variation
> in nutrient supply. Tumour tissue is not uniform. **Does the relationship
> between acetyl supply and acetylation appear in tissue, where supply genuinely
> varies and non-tumour cell types are present?**

Both answers are publishable. Agreement with Step 1 gives a null replicated
across two unrelated systems. Disagreement makes the tissue-versus-culture
difference itself the finding, and points directly at spatial heterogeneity.

---

## 2. Data, fixed in advance

CPTAC glioblastoma **discovery** cohort, from the Proteomic Data Commons:

| Role | Study | Approx. n |
|---|---|---|
| Metabolome (the predictors) | `PDC000552` | 83 |
| Acetylome (the outcome) | `PDC000245` | 111 |
| Proteome (covariate construction) | `PDC000204` | 111 |
| Clinical / genotype (`TP53`, `IDH`, grade) | study metadata | — |

Analysis set = cases with **both** metabolome and acetylome. Expected n ≈ 83.

**Confirmatory cohort, held back and not examined until the discovery analysis is
complete and written down:** acetylome `PDC000450`, metabolome `PDC000546`,
proteome `PDC000446` (n ≈ 85).

---

## 3. Variables, fixed in advance

**Primary predictor — acetyl supply score.** Mean of the z-scores of citrate and
isocitrate if reported separately; the single combined peak if reported together.
Acetate and acetylcarnitine are added if and only if present in the metabolite
list. The composition is recorded before modelling and not altered afterwards.

**Secondary predictors, each tested individually:** every metabolite above that is
present, plus the acetylcarnitine-to-free-carnitine ratio if both are measured.

**Negative-control predictors:** lactate and glutamine, or if absent, the two most
abundant measured metabolites with no role in acetyl-group donation, chosen from
the metabolite list by name before any model is run.

**Primary outcome — global acetylation index.** Median intensity across all
acetyl-lysine sites per tumour. If histone peptides are identifiable, a
histone-only index is computed and reported alongside, but the all-sites index is
primary.

**Site-level p53 outcome, checked first and reported either way.** The acetylome
site table is searched for TP53 peptides at K120, K164, K320, K370, K372, K373,
K381, K382. Expectation going in is that they are absent. If present in ≥ 30
tumours they become an additional primary outcome. If absent, that is recorded as
a result and the analysis proceeds on the global index.

**Covariates, all three mandatory in the primary model:** tumour purity,
proliferation score, and `IDH` mutation status. Purity and proliferation are built
from the proteome by a stated method, fixed before modelling.

---

## 4. The model, fixed in advance

```
acetylation_outcome ~ predictor + purity + proliferation + IDH_status
```

Ordinary least squares with HC3 robust standard errors. Every predictor × outcome
combination — supply score, individual metabolites, negative controls — is run,
and **one Benjamini–Hochberg correction is applied across the entire set at once.**
No family is corrected separately.

The unadjusted model is run as well, but it is **descriptive only**. Step 1 showed
unadjusted associations in this kind of data are driven by sample composition.
The covariate-adjusted model is the test; the unadjusted one may not be reported
as the headline under any circumstance.

---

## 5. The gate

**B1 — Signal.** At least one acetyl-supply predictor is associated with the
acetylation outcome at BH q < 0.05 **in the covariate-adjusted model**.

**B2 — Specificity.** The strongest acetyl-supply predictor's effect exceeds the
strongest negative-control predictor's effect. Step 1 failed on exactly this, and
control metabolites performed as well as real ones.

**B3 — Direction.** The effect is positive. More supply, more acetylation. A
significant negative association does not pass; it indicates a confound.

**B4 — Magnitude.** |Spearman ρ| ≥ 0.30 for the strongest association, which is
about 9% of variance. Step 1's associations reached only ρ ≈ 0.14 and were
confounding. Below 0.30 the finding cannot support any spatial or clinical claim
built on top of it, so it is recorded as "detectable but too small to build on"
rather than as a pass.

### Outcomes

| Result | Reading | Action |
|---|---|---|
| B1–B4 all pass | Supply predicts acetylation in tissue though not in culture | Open the confirmatory cohort. Only on replication does the project continue to Step 3 |
| B1 passes, B4 fails | Real but too weak to support the downstream argument | Report both nulls together. Do not proceed |
| B1 passes, B2 fails | Same confounding failure as Step 1 | Treat as a null; report the mechanism of the confound |
| B1 fails | Null replicated in tissue | **Stop.** Write up the two-system null as the result |

**The confirmatory cohort is not opened unless B1–B4 all pass.** Looking at it
after a failure, to see whether it rescues the result, invalidates it as a
replication.

---

## 6. Secondary question — NAA

NAA is not measured in CCLE, so it has never been tested. If the CPTAC metabolite
list contains N-acetylaspartate, one additional pre-specified test is run:

> Is NAA associated with the global acetylation index, with purity, proliferation
> and `IDH` status in the model?

This is **reported descriptively and does not affect the gate.** NAA in brain
tissue is dominated by neuronal content, so any association is open to the reading
"fewer neurons" as much as "less acetyl supply", and this analysis cannot
separate the two. That ambiguity is stated whatever the result.

---

## 7. Declared in advance so it cannot be done quietly later

The following would each invalidate the result, and none will be done:

- Changing the acetyl supply score's composition after seeing which metabolites
  associate.
- Dropping purity, proliferation or `IDH` because the result is stronger without.
- Switching the primary outcome from the global index to the histone-only index,
  or vice versa, based on which performs better.
- Correcting families of tests separately to raise the number of hits.
- Removing tumours as outliers on any rule not fixed before modelling.
- Reporting the unadjusted model as the primary result.

Deviations forced by the data — a missing metabolite, an unusable covariate — are
permitted, but each one is written into the results with the reason, at the time
it happens.

---

## 8. Honest power note

At n ≈ 83 the study can reliably detect |ρ| ≈ 0.30 and above, which is why B4 is
set there. It cannot reliably detect |ρ| ≈ 0.15. **A null result therefore means
"no effect large enough to matter here", not "no effect exists."** That wording
goes into the write-up unchanged.
