# CPTAC GBM matched acetylome–metabolome association screen

## First-pass result

Screened **429,874 feature pairs** across 75 matched cases using pairwise-complete Spearman rank correlations. Acetylation sites and metabolites had to be measured in at least 60 of 75 cases; each tested pair had at least 50 complete cases. Benjamini–Hochberg FDR was calculated across the full tested family. The correlation p-values use the standard t approximation.

### Strongest identified metabolite association

- Acetylation site: **ME3 K181** (`NP_001014811.1:k181`)
- Metabolite: **3-phosphoglycerate**
- Spearman rho: **+0.673**, n=61; approximate p=2.80e-9; global BH q=3.67e-5
- Sensitivity check: partial Spearman rho **+0.678** after controlling for TMT plex and molecular subtype. Leave-one-case-out rho ranged from +0.659 to +0.712. Excluding the six IDH-mutant subtype cases gave rho=+0.711 (n=58).

This is a strong exploratory candidate, not evidence that acetylation causes a metabolite change. The acetylome values are site-level TMT log ratios and have not been adjusted for abundance of the corresponding parent protein.

### Strongest overall association

- **CA1 K128** with **Unknown 021**: rho=+0.746, n=75, global BH q=6.47e-9.
- Several top associations with Unknown 021 involve acetylated hemoglobin features (HBA1, HBB, HBD). Unknown 021 is not chemically identified in the local metabolomics table, so this is not ready for biological interpretation. The hemoglobin pattern could reflect tissue composition or another shared factor and needs follow-up.

### IDH-related metabolite check

For **2-hydroxyglutaric acid**, the strongest site association was CLIP2 K859 (rho=-0.402, n=61, q=0.174); after controlling for TMT plex and molecular subtype, rho=-0.275. No 2-hydroxyglutaric-acid pair passed q<0.05 in this screen. The metabolite is labeled 2-hydroxyglutaric acid and is not enantiomer-specific in the local data.

## Other high-ranked named-metabolite pairs

- DLD K283 – creatinine: rho=+0.650, n=61, q=1.34e-4; covariate-adjusted rho=+0.434.
- INA K398 – L-mimosine: rho=+0.621, n=65, q=2.72e-4; covariate-adjusted rho=+0.620.

The covariate-adjusted values are sensitivity checks on the top-ranked pairs; their q-values are not adjusted-screen results. Features can be redundant or strongly correlated with one another.

## Files

- `cptac_acetylome_metabolome_associations.csv.gz`: all 429,874 tested pairs, ranked by absolute rho, with n, rho, approximate p, and global BH q.
- `cptac_association_top_pairs_adjusted.csv`: selected top pairs with raw and covariate-adjusted rho; this is a diagnostic subset, not a second FDR screen.
