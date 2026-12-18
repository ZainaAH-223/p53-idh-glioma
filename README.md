# Does IDH mutation selectively weaken p53 in glioma?

**CBIO7102 course project (MBZUAI) · Zaina Alhemeiri and Asma Khalil · Final report, December 2026**

p53 has two output arms. The *canonical* arm (p21, PUMA, NOXA: arrest and apoptosis) needs p53 to be acetylated; the *metabolic* arm (TIGAR, GLS2, SLC7A11) does not (p53-3KR mouse, Li et al. 2012; Jiang et al. 2015). We ask whether IDH-mutant gliomas, which carry a large metabolic perturbation, show lower p53 target output and whether the loss is selective to the acetylation-dependent arm.

## Final result in one paragraph
Using a locked analysis contract (v2, gene-set hash `51d6d7c4d5b6`, fixed before any cohort was analysed) applied identically to three cohorts, IDH mutation is associated with lower canonical (acetylation-dependent) p53 output relative to the metabolic arm in every cohort, but the strength of support differs. **TCGA** passes all four pre-registered gate criteria (canonical β = −0.38, p < 0.001; selectivity contrast β = −0.29, p < 0.001), but the canonical effect collapses once immune, EMT, inflammation and hypoxia signatures are adjusted for (β = −0.05, p = 0.49). In **CPTAC**, histone acetylation statistically carries about a third of the IDH effect (indirect a×b = −0.33, 95% CI −0.81 to −0.02), but the cohort has too few IDH-mutant tumours to pass the gate and the indirect effect does not survive tissue-composition adjustment. **GLASS** reproduces the direction, passing when TP53 is modelled as a covariate (contrast β = −0.42, p = 0.003) and narrowly failing in the TP53-wild-type-only model (p = 0.055). Our answer is *partly*. Every number and its source file: [`milestone2/README.md`](milestone2/README.md).

## Milestone 1 result (midterm, superseded)
In TCGA glioma with intact *TP53* (n = 359, 183 IDH-mutant), canonical p53 target output is lower in IDH-mutant tumours (−0.38 SD, p = 3e-7; reproduced independently at −0.40), but the pre-specified metabolic arm is lower too (−0.48), so selectivity is not supported (interaction +0.10, p = 0.16). The selectivity answer depends on gene choice and on the direction of *SLC7A11* (a p53-repressed target). In CPTAC glioblastoma, where acetylation is measured, histone acetylation is *inversely* related to canonical output (ρ = −0.53; −0.34 after tissue-composition adjustment). Full numbers: [`milestone1/RESULTS.md`](milestone1/RESULTS.md).

## Repository layout
```
README.md  LICENSE  CITATION.cff  requirements.txt  .gitignore
docs/                 planning notes, handoff notes, analysis contract, audit
week1-4_pdc/          early PDC000245 acetyl-site exploration
milestone1/                all Milestone 1 data, code and results  → milestone1/README.md
milestone2/                final report analyses (contract v2), results and figures  → milestone2/README.md
_to_delete/           files set aside for deletion (not tracked)
```

## Reproduce the final report
Requirements: [Pixi](https://pixi.prefix.dev/latest/). Linux, or macOS on Intel or Apple silicon (the platforms in `pixi.toml`).

```bash
git clone https://github.com/ZainaAH-223/p53-idh-glioma.git
cd p53-idh-glioma
pixi install --locked          # exact package versions from pixi.lock
pixi run selftest              # locked pipeline on synthetic data, no downloads: every verdict should read PASS
# download the raw data listed in milestone2/README.md (TCGA, CPTAC, GLASS) into the folders given there
pixi run verify-data           # SHA-256 check of the TCGA/CPTAC downloads
pixi run reproduce             # rebuilds every number in the final report (about 3 minutes)
```
Without Pixi: `pip install -r requirements.txt` (Python 3.10), then `bash milestone2/run_final.sh`. All tasks: `pixi task list`.

GLASS cannot be downloaded by a script: its files need a signed-in Synapse account and a data-use agreement, so that one step is manual.

**Tested on 2026-12-18:** from the raw data on a clean Python 3.10.12 environment with the pinned packages (Linux, 4 cores, 4 GB RAM), every result file behind a number in the report was reproduced byte-for-byte; the full run took about 3 minutes, mostly the 5,000-resample mediation bootstrap.

## Reproduce Milestone 1
```bash
pip install -r requirements.txt          # Python 3.10
# download the raw data listed in milestone1/data/README.md into milestone1/data/raw/
cd milestone1
bash run_milestone1.sh                   # rebuilds matrices, runs all Milestone 1 analyses and figures
```
Verify the downloaded inputs (from `milestone1/`) with `python3 scripts/build/verify_manifest.py raw` (SHA-256 against `milestone1/data/MANIFEST.csv`). The full pipeline runs in about 1 minute. Every number on the slides is mapped to its script and output file in `milestone1/RESULTS.md`.

## FAIR summary
| | How |
|---|---|
| Findable | `CITATION.cff`; every dataset listed with its persistent identifier (PDC, GEO, Firehose date, DepMap/PRISM release) in `milestone1/data/README.md` |
| Accessible | Raw data are public and re-downloadable from the listed URLs; not redistributed here (`.gitignore`) |
| Interoperable | Plain TSV/CSV, HGNC gene symbols, documented sample-ID conventions and a data dictionary (`milestone1/matrices/DATA_DICTIONARY.md`) |
| Reusable | MIT licence for code; provenance table (`milestone1/SCRIPTS.md`); pinned environment; checksums; fixed random seeds |

## Licence
Code and documentation: MIT (see `LICENSE`). Data remain under their providers' terms.
