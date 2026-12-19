# Step 1 — CCLE premise test: how to run it

This is the neuron-free gate. It asks one question: **do acetyl-CoA-related
metabolites predict histone acetylation across ~900 cancer cell lines?**
A null here closes the acetylation arm before any tumour tissue is touched.

Everything is in `step1_ccle_premise.py`. It takes about one minute to run.

---

## 1. Get the two files (one time, ~5 minutes)

Go to **https://depmap.org/portal/data_page/** and download, from the current
DepMap release or the CCLE legacy set:

| What | Looks like | Contents |
|---|---|---|
| CCLE metabolomics | `CCLE_metabolomics_*.csv` | 225 metabolites × ~928 lines (Li et al. 2019, *Nat Med*) |
| Global Chromatin Profiling | `CCLE_GlobalChromatinProfiling_*.csv` | ~42 histone marks × ~900 lines |
| Sample info *(optional)* | `sample_info.csv` / `Model.csv` | lineage, used as a covariate |

Filenames change between releases — the script does not depend on them. It also
does not depend on column names: it detects the ID column, matches metabolites
by substring, and classifies marks by whether their names contain `ac` or `me`.

## 2. Run it

```bash
pip install pandas numpy scipy statsmodels matplotlib

python3 step1_ccle_premise.py \
  --metabolomics CCLE_metabolomics_20190502.csv \
  --chromatin    CCLE_GlobalChromatinProfiling_20181130.csv \
  --sample-info  sample_info.csv \
  --covariates   lineage \
  --outdir       step1_results
```

Run it **first without** `--covariates`, then with. If the result only survives
unadjusted, lineage is carrying it and you say so.

## 3. Read the verdict

```
step1_results/
  step1_results.csv     every test: beta, robust SE, Spearman rho, p, BH q
  gate_a.json           machine-readable gate decision
  gate_a_forest.png     composite score vs every mark, acetyl vs methyl
  gate_a_top_hit.png    scatter of the strongest association
  step1_log.txt         full run log, including what matched what
```

---

## The gate, pre-specified

Fixed before looking at any output. One BH correction spans **every** test —
acetyl marks, methyl control marks, axis metabolites and negative-control
metabolites together.

- **A1** — at least one acetyl-CoA-axis metabolite associates with at least one
  histone acetyl mark at q < 0.05.
- **A2** — the composite acetyl-supply score's effect keeps the same sign across
  ≥ 70% of the significant acetyl marks.
- **A3 (specificity)** — |effect| is larger for acetyl marks than for
  methylation-only marks (one-sided Mann-Whitney, p < 0.05).

| Outcome | What it means | What to do |
|---|---|---|
| All three pass | Acetyl supply moves acetylation, specifically | Proceed to Step 2 (CPTAC) |
| A1 fails | Supply does not move the largest acetyl sink there is | **Stop.** The premise is dead; report the null — it is a real finding about what metabolism does not control |
| A1 passes, A3 fails | Something moves all chromatin marks equally — a generic cell-state or growth axis, not acetyl supply | Rerun with lineage and growth rate; if it still fails, the mechanism is not substrate supply |

Exit code is `0` on pass or conditional, `1` on a clean null, `2` on a data problem.

---

## Design choices worth defending

**Composite score, not a single metabolite.** Built as the mean z-score of
citrate, acetate and acetylcarnitine — three independent windows onto the same
pool. Each is also tested on its own, so you can see which one carries it.

**Methylation marks as a built-in negative control.** This is what separates
"acetyl supply drives acetylation" from "fast-growing lines have more of
everything". Without it, A1 alone is close to uninterpretable.

**Lactate and glutamine as negative-control predictors.** Abundant metabolites
with no acetyl-donor role. If they predict acetylation as well as citrate does,
the signal is metabolic activity in general.

**HC3 robust standard errors.** Metabolite distributions are heavy-tailed and
heteroskedastic; ordinary SEs would be optimistic.

**A minimum of 30 complete cases per model**, and features with fewer than 20
non-missing values are dropped. CCLE's two assays do not cover identical lines.

---

## If it stops with an error

- **"fewer than 50 shared lines"** — the two files are keyed differently (one on
  `CCLE_ID` like `A549_LUNG`, the other on `DepMap_ID` like `ACH-000681`). Map
  one to the other through `sample_info.csv` and rerun.
- **"none of citrate / acetate / acetylcarnitine found"** — open the metabolomics
  header and extend the `ACETYL_AXIS` dictionary at the top of the script.
- **"no acetyl marks detected"** — check the chromatin file's mark naming and
  adjust `classify_marks`.

---

## Validation already done

The code was verified against three synthetic datasets with known planted truth
before being handed over:

| Planted truth | Expected | Observed |
|---|---|---|
| Acetyl supply → acetyl marks (β=0.45), methyl unaffected | PASS | PASS — β recovered at 0.47, A3 p = 1.6×10⁻⁴ |
| No effect anywhere | FAIL | FAIL — 0 hits, verdict "premise not supported" |
| Supply → acetyl **and** methyl marks equally | CONDITIONAL | CONDITIONAL — A1 passed, A3 failed as designed |

So the gate is not a rubber stamp: it rejects a null and it catches a
non-specific confound. The dry-run outputs are in `dryrun/` — those numbers are
synthetic and are not a biological result.
