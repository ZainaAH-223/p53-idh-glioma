# Use of AI tools

We used Claude (Anthropic) as an assistant during this project (October to December 2026). During the
analysis, it helped write and debug parts of the Python code in this repository, including the scoring,
regression and mediation scripts. All analytic decisions, including the gene sets, the regression
specification, the gate criteria and the mediation framework, were made by us and fixed in the locked
analysis contract (`docs/ANALYSIS_CONTRACT_v2.md`, gene-set hash `51d6d7c4d5b6`) before any cohort was analysed.

For the final report and this repository, Claude helped create the figures (`milestone2/scripts/figures/`),
suggested layout structures for some report sections, set up the reproducibility tooling (`pixi.toml`,
`milestone2/run_final.sh`, the GitHub Action) and was used for grammar and clarity editing. The final text
was written in our own words and every reference was verified by us. Every number reported was checked
against the output files in `milestone2/results/`, and the interpretation and conclusions are our own.
We take full responsibility for the content of this repository and the report.
