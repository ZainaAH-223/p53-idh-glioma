# Analysis contract v2 (locked 2026-12-05)

**Contract hash: `51d6d7c4d5b6`** (first 12 characters of the SHA-256 of `milestone2/gene_sets_v2.json`, sorted keys, 2-space indent).
Both analysts' scripts must load genes from that file and print this hash before reporting any result.

## What changed from v1

| Item | v1 | v2 | Why |
|---|---|---|---|
| SLC7A11 | averaged with + sign | **sign −1** | p53 represses SLC7A11, so lower expression means more p53 activity |
| Proliferation genes | 9 genes in TCGA, 10 different genes in CPTAC | **one 9-gene list for all cohorts** | scores must be comparable across cohorts |
| Gene matching | upper-cased names (dropped C12orf5/TIGAR) | exact symbol, TIGAR alias C12orf5 | fixes the v1.0 TIGAR bug |
| Cohorts | TCGA, CPTAC | TCGA, CPTAC, **GLASS** (primary tumours) | replication |

## Gene sets (unchanged otherwise)

- **Canonical (outcome):** CDKN1A, MDM2, BAX, BBC3, PMAIP1, GADD45A
- **Metabolic (outcome):** SLC7A11 (−1), TIGAR, GLS2, SESN1, SESN2
- **Proliferation (covariate):** MKI67, PCNA, TOP2A, MCM2, MCM3, MCM7, RRM2, TYMS, CCNB1
- **Neuronal (covariate):** SNAP25, SYT1, RBFOX3, NEFL, NEFM, SYN1, GAD1, SLC17A7 (genes present in each cohort)

## Fixed analysis rules

- Primary tumours, TP53-wild-type only.
- Score = z-score each gene across tumours within a cohort, multiply by its sign, average within the set.
- OLS with HC3 robust SE: outcome ~ IDH + age + sex + grade + proliferation + neuronal.
- Selectivity = per-tumour contrast (canonical − metabolic) regressed on IDH, same covariates.
- Fewer than 5 IDH-mutant tumours → report direction only.

## Not changed after seeing results

The gene lists above were not altered to improve any result. Any further change needs a v3 with a new hash, agreed by both analysts.
