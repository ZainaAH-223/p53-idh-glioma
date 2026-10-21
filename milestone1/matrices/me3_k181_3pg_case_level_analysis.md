# ME3 K181 vs 3-phosphoglycerate — case-level check

## Method
Case-level matched matrix (`cptac_matched_sample_feature_matrix.csv`, 75 cases), restricted to
the 61 cases with both `acetyl:ME3:NP_001014811.1:k181` and `metabolite:3-phosphoglycerate`
measured. Spearman rank correlation, leave-one-case-out sensitivity check, and IDH1 status
joined from `all_subtypes.v5.1.tsv` (`IDH1_alter_status` column; `Missense` = mutant, `NA` =
unannotated, not confirmed wild-type).

## Result
- n = 61, Spearman rho = 0.673, p = 2.80e-9 (reproduces the handoff's screened value exactly).
- Leave-one-case-out: rho ranges 0.659-0.712 across all 61 exclusions — no single case drives
  the correlation.
- Of the 6 IDH1-missense cases in the subtype file, only 3 (C3L-02708, C3L-02900, C3N-00663)
  have complete data for this specific pair. All 3 sit in the upper range of both acetylation
  and metabolite values, but the correlation holds without them (handoff reported rho=0.711,
  n=58, when excluding all 6 IDH-mutant subtype cases).
- Rank-residual screen flagged C3L-02900, C3N-01515, C3L-03407, C3N-02788, C3N-02770 as the
  largest deviations from the trend — none are extreme leverage points in the leave-one-out
  check above, so none look like they're artificially inflating the association.

## Limitations (carried over from the handoff, still unresolved)
- ME3 K181 is a site-level TMT log ratio, not adjusted for total ME3 protein abundance — this
  is an association with the acetylation *signal*, not demonstrated acetylation occupancy.
- Only 6/75 cases have confirmed IDH1-mutant status; the remaining 69 are unannotated `NA`,
  not confirmed wild-type. No IDH2 calls are available locally.
- This is one correlation out of 429,874 screened pairs (BH q=3.67e-5 globally), so it has
  passed multiple-testing correction, but it is still an association, not a mechanism.

## Files
- `me3_k181_vs_3pg_case_level.png` — the plot
- `me3_k181_3pg_leave_one_out.csv` — full leave-one-out rho table (61 rows)
