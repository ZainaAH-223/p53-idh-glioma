# ME3 K181 vs 3-phosphoglycerate: adjustment for total ME3 protein

Data: CPTAC GBM proteome (PDC000204, gene-level TMT log ratios) matched to the 75-case cohort by aliquot -> case ID.
ME3 protein was available for 75/75 cases; 61 cases have K181, 3-phosphoglycerate and ME3 protein.

| Test (Spearman, n=61) | rho | p |
|---|---|---|
| K181 vs 3PG (unadjusted) | 0.673 | 2.8e-9 |
| ME3 total protein vs 3PG | -0.095 | 0.47 |
| K181 vs ME3 total protein | 0.084 | 0.52 |
| K181 vs 3PG, partial on ME3 protein (rank-residual) | 0.687 | 1.0e-9 |
| Same, 95% bootstrap CI (2000 resamples) | 0.521 to 0.795 | |
| Same, using unshared-peptide ME3 protein | 0.687 | 1.0e-9 |

Interpretation: ME3 protein level is essentially unrelated to both K181 and 3PG, so the K181 association is not a protein-abundance artifact.
Limits: still an association (not causation); TMT ratios are relative, not stoichiometry; no site occupancy measured; single cohort, no independent replication yet; this is one pair chosen from a 429,874-pair screen (BH q=3.67e-5).
Files: me3_k181_protein_adjustment.png, me3_k181_protein_adjusted_table.csv
