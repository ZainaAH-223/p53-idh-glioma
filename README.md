# Does IDH mutation selectively weaken p53 in glioma?

**CBIO7102 course project (MBZUAI) · Zaina Alhemeiri and Asma Khalil · Milestone 1 (midterm, 22 Oct 2026)**

p53 has two output arms. The *canonical* arm (p21, PUMA, NOXA: arrest and apoptosis) needs p53 to be acetylated; the *metabolic* arm (TIGAR, GLS2, SLC7A11) does not (p53-3KR mouse, Li et al. 2012; Jiang et al. 2015). We ask whether IDH-mutant gliomas, which carry a large metabolic perturbation, show lower p53 target output and whether the loss is selective to the acetylation-dependent arm.

## Milestone 1 result in one paragraph
In TCGA glioma with intact *TP53* (n = 359, 183 IDH-mutant), canonical p53 target output is lower in IDH-mutant tumours (−0.38 SD, p = 3e-7; reproduced independently at −0.40), but the pre-specified metabolic arm is lower too (−0.48), so selectivity is not supported (interaction +0.10, p = 0.16). The selectivity answer depends on gene choice and on the direction of *SLC7A11* (a p53-repressed target). In CPTAC glioblastoma, where acetylation is measured, histone acetylation is *inversely* related to canonical output (ρ = −0.53; −0.34 after tissue-composition adjustment). Full numbers: [`milestone1/RESULTS.md`](milestone1/RESULTS.md).

## Repository layout
```
README.md  LICENSE  CITATION.cff  requirements.txt  .gitignore
docs/                 planning notes, handoff notes, analysis contract, audit
week1-4_pdc/          early PDC000245 acetyl-site exploration
milestone1/                all Milestone 1 data, code and results  → milestone1/README.md
_to_delete/           files set aside for deletion (not tracked)
```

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
