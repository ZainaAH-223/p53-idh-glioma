# TCGA GBM/LGG under the v2 gene-set contract

**Does IDH mutation selectively weaken the acetylation-dependent arm of p53 in
*TP53*-wild-type glioma?** Run on TCGA GBM/LGG, 370 *TP53*-wild-type tumours
(192 IDH-mutant, 178 IDH-wild-type), 343 with complete covariates. OLS with HC3
robust standard errors, adjusted for age, sex, grade, proliferation and neuronal
content. Contract hash `51d6d7c4d5b6`.

## Result

Under the locked contract the answer is yes. The canonical arm falls (−0.342,
p = 1.2e−05), the metabolic arm does not (−0.030, p = 0.625), and the contrast
between them — the only quantity that can support the word *selective* — is
−0.311, p = 3.3e−05.

That result rests entirely on one scoring choice. The contract gives *SLC7A11* a
sign of −1, because p53 represses it, so a fall in *SLC7A11* is read as high p53
output. Remove that single inversion and the contrast is **+0.071, p = 0.332** —
not weaker but absent, and pointing the other way, with the metabolic arm
(−0.413) now falling further than the canonical arm. The canonical arm is
identical under both conventions; only the metabolic arm moves.

![Selectivity exists only when SLC7A11's sign is flipped](figures/fig2_sign_flip.png)

The arithmetic is checkable by hand, because each module coefficient is the mean
of its genes' coefficients:

```
canonical            = (-0.729 - 0.246 + 0.280 - 1.053 - 0.202 - 0.102) / 6 = -0.342
metabolic, flipped   = (-1.083 - 0.039 + 0.082 - 0.068 + 0.957) / 5        = -0.030
metabolic, unflipped = (-1.083 - 0.039 + 0.082 - 0.068 - 0.957) / 5        = -0.413
```

The metabolic arm is not preserved. It holds *TIGAR* at −1.083 and *SLC7A11* at
−0.957 — two of the three largest effects in the dataset — and the sign flip
turns one of them positive so that they cancel. It averages to zero because it
is violently split, not because it held steady.

## Per-gene: the mechanism is inverted

With the `TIGAR`/`C12orf5` alias resolved, *TIGAR* enters the analysis for the
first time and is the largest and most significant effect anywhere in the output.

![Per-gene effects against what the 3KR mouse predicts](figures/fig1_per_gene.png)

None of the three genes Jiang et al. identify as acetylation-dependent falls.
*CDKN1A* rises (+0.280). Meanwhile *TIGAR*, which the mouse says is retained,
drops by more than a standard deviation at p = 8.7e−21, and *MDM2*, also
retained, falls. The canonical arm's −0.342 is carried by *GADD45A* (−1.053) and
*BAX* (−0.729), the two genes in that set the 3KR mouse never tested; remove them
and the arm is close to flat.

## Everything else

**Other sensitivities change nothing.** Moving *MDM2* to the metabolic arm, where
the 3KR paper puts it, leaves the contrast at −0.311. Dropping grade — which is
near-collinear with IDH status and partly a consequence of it — gives −0.276. The
contract is robust to every objection except the one it depends on.

**Subtypes.** 164 oligodendroglioma, 28 astrocytoma, 174 IDH-wildtype; the
population restriction removes most astrocytomas because they are usually
*TP53*-mutant, leaving the IDH-mutant arm ~85% oligodendroglioma. The IDH effect
is not estimable *within* a subtype, since every astrocytoma and oligodendroglioma
is IDH-mutant. Against the IDH-wildtype reference the contrast appears in both at
similar size (astrocytoma −0.390, p = 0.004; oligodendroglioma −0.318,
p = 3.3e−05), so the pattern is not confined to the codel group — though both
inherit the same sign-flip dependency.

**Survival.** Only the IDH-wild-type stratum can be read (95 deaths): canonical
HR 1.41 [0.94, 2.09], p = 0.094 — not significant, and above 1, meaning higher
p53 output with worse survival, the opposite of the prediction. The IDH-mutant
stratum has 17 deaths and intervals running to 18; report the count, not the
estimate.

## How to report it

> Under the pre-specified scoring, the canonical arm falls selectively (contrast
> −0.311, p = 3.3e−05). That result depends entirely on the sign inversion
> applied to *SLC7A11*: without it the contrast is +0.071 (p = 0.332). At gene
> level, none of the three targets the p53-3KR mouse identifies as
> acetylation-dependent falls, while *TIGAR*, identified as retained, shows the
> largest decrease in the dataset.

Keep both halves in the same sentence. The contract was locked in advance and is
internally consistent, but pre-registration protects against flexibility, not
against a choice being wrong.

## Reproducing

```bash
pip3 install pandas numpy scipy statsmodels lifelines matplotlib

python3 run_tcga_v2.py \
    --genes      gene_sets_v2.json \
    --expression TCGA.GBMLGG.sampleMap_HiSeqV2 \
    --mutations  lgggbm_tcga_pub/data_mutations.txt \
    --clinical   lgggbm_tcga_pub/data_clinical_patient.txt \
    --samples    lgggbm_tcga_pub/data_clinical_sample.txt \
    --outdir     results/tcga_v2 \
    --survival --sensitivities

python3 make_figures.py          # regenerates figures/
```

Expression comes from UCSC Xena and is **not** in the cBioPortal tarball, which
carries mutations, CNA and clinical only. `GRADE` lives in
`data_clinical_sample.txt`, not the patient file. *RBFOX3* is absent from the
Xena matrix, so the neuronal covariate uses 7 of its 8 genes.

Verified before use against real TCGA metadata with a synthetic expression
matrix: a planted selective effect returned contrast −0.673 (p = 5.7e−13), a
planted equal-arms effect returned −0.003 (p = 0.97).

## Not done

- GSEA — not run; the existing script was not available to point at the v2 model
- GLASS replication — downloaded, never run; filter to one sample per patient first
- Normal-brain comparison for *SLC7A11* via the Xena TCGA/GTEx recompute
- CPTAC acetylome mediation, the formal version
