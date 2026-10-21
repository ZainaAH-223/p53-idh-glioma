# Integrated step-by-step plan for p53 and metabolism in glioma

## Purpose

This plan reconciles the team roadmap, the partner's research plan, and data already staged in the project. The primary question is whether glioma metabolic state is associated with p53 acetylation and p53 pathway output. The analysis will distinguish direct measurement of p53 acetylation from global histone acetylation and from RNA-based predictions.

## Comparison and decisions

| Topic | Team roadmap and current work | Partner plan | Reconciled decision |
|---|---|---|---|
| Main question | Acetyl-CoA availability, p53 acetylation, glioma; TP53 × IDH as a test | Explores multiple PTM axes and later pivots back to acetylation; redox remains prominent | Keep acetylation as the primary project axis, with redox/NADPH as a secondary arm if the available data support it. The partner document contradicts itself across sections: its §0c and recommended path prioritize acetylation, while WP2/Week 1 still frame redox as the spine. |
| Direct p53 acetylation | Week 4 searched PDC000245; no TP53 acetyl-K PSMs found | Recommends rechecking PTMs and expects p53 sites may be absent | The local scan found zero TP53 PSMs among 573,239 PSM rows in PDC000245. Treat this acetylome as having no detected TP53 acetyl-peptide unless a broader peptide/site-table check changes that result. |
| Histone proxy | H3 acetylated peptides found | Proposes global acetylation index and histone subset; CCLE global chromatin profile as a positive-control setting | Use histone acetylation only as a proxy for cellular/chromatin acetylation state, never as a measurement of p53 acetylation. CCLE Global Chromatin Profiling measures histone H3 marks, not p53 or acetyl-CoA. |
| CPTAC matched size | Current local matrix has 75 matched tumor cases, 15,027 acetylsite features, and 134 metabolite features | Plan quotes about 83 discovery matches and about 85 confirmatory matches | Use n=75 for analyses from the current local files. First reconcile file versions, sample maps, and exclusions before adopting the partner plan's larger counts. |
| Acetyl-CoA | Not present in downloaded CPTAC or Workbench metabolite feature names | Partner suggests cofactor-related metabolites and identifies acetyl-CoA as a pathway score | No current downloaded metabolomics matrix directly measures acetyl-CoA. Use measured proxies only with explicit labels; inspect CCLE metabolomics feature names before assuming acetyl-CoA is available there. |
| Transcriptome cohorts | MSKCC, GLASS, Ivy GAP, Visium | Adds TCGA, extra paired cohorts, flux modelling, and several spatial resources | Start with data already staged and sources already inventoried. Add partner-proposed sources only after accession, sample overlap, modality, and access are verified. |
| Sample availability | MSKCC archive has clinical/genomic data but no RNA-seq; GLASS needs Synapse sign-in; Ivy GAP FPKM is local | Partner describes MSKCC as the design cohort, GLASS as longitudinal, and proposes broad RNA/flux integration | Use MSKCC for genotype and clinical analyses only unless a compatible expression matrix is separately acquired. Use GLASS expression only for accessible samples/files. Do not presume the partner's cohort counts apply to the local releases. |
| Spatial data | Candidate Visium sources are inventoried; files are not downloaded | Recommends many Visium accessions, Ivy anatomical references, and inferred spatial scores | Download candidate Visium sources after confirming metadata and overlap. Analyze by study/platform first; RNA-based spatial scores are predictions, not measured metabolite maps. Defer complex cell2location/MEFISTO work until core cohort harmonization succeeds. |

## Step-by-step execution

### Step 1 — Freeze the question and evidence levels

Write the primary hypothesis as: **glioma metabolic state is associated with measured acetylation signals and with p53 pathway output, with TP53 and IDH status treated as biological modifiers.**

Keep three evidence levels separate in all tables and figures:

1. **Direct p53 acetylation:** site-specific TP53 acetyl-peptide or site-specific assay. None has been detected in the current PDC000245 scan.
2. **Global/histone acetylation:** measured acetylated histone or other protein sites. This is not p53-specific.
3. **Predicted p53 output:** RNA-based target-gene scores. This does not establish protein acetylation.

**Deliverable:** one-page analysis specification naming the primary outcome, secondary outcomes, covariates, and claims each data type can support.

### Step 2 — Reconcile and lock the CPTAC sample set

Use the existing raw PDC files and aliquot-to-case mapping to create a sample audit. Reconcile tumor/normal labels, duplicated aliquots, assay availability, and case IDs for acetylome, metabolome, proteome, and genotype/clinical data. Reproduce the 75-case overlap and explain the discrepancy with the partner plan's approximately 83 cases before analysis. Check the confirmatory-study files and IDs before adding that cohort.

Do not use the number of PSM rows as a biological sample count. The local PSM search found zero TP53 PSMs and identified histone acetyl-peptides, including H3K14ac.

**Deliverables:** locked CPTAC sample manifest, updated sample map, and a short reconciliation note.

### Step 3 — Inventory metabolite and acetylation coverage

For every metabolomics/acetylation source, build an explicit feature catalog with feature name, identifier, assay, missingness, and annotation confidence. The already downloaded CPTAC and Workbench metabolite features do not include acetyl-CoA. Separate direct acetyl-CoA from related pathway metabolites such as citrate, acetate, NAA, and lipid features.

Acquire CCLE metabolomics and CCLE Global Chromatin Profiling files. Verify which cell lines have both assays, whether acetyl-CoA is actually in the metabolite file, and which histone H3 acetylation marks are reported. Map CCLE names to DepMap ModelIDs and deduplicate overlapping CCLE/DepMap models.

**Gate A:** if there is no direct acetyl-CoA feature in a cohort, label its analysis as a proxy/pathway association, not an acetyl-CoA measurement.

**Deliverables:** feature dictionary and assay-overlap table.

### Step 4 — Run the CCLE cell-line premise test

In the subset of glioma/GBM cell lines with matched metabolomics and histone profiles, test whether measured acetyl-CoA (if present) or carefully defined proxy metabolites associate with histone acetylation. Include TP53/IDH status and relevant model covariates where available. Keep histone marks separate rather than collapsing them prematurely into one score. DepMap CRISPR/drug-response data can be an exploratory extension for `ACLY`, `ACSS2`, `EP300`, `CREBBP`, `SIRT1`, and `HDAC1/2`; dependency is not an acetylation measurement.

**Gate B:** if the matched-model count is too small or the metabolite is absent, report that limitation and use CCLE only for hypothesis generation. Do not claim a null for acetyl-CoA if it was not measured.

**Deliverables:** model-level analysis table and a plot of metabolite versus histone acetylation.

### Step 5 — Analyze the matched CPTAC acetylome–metabolome cohort

Start with the locked discovery cohort and use the current local overlap of 75 cases until the sample audit justifies another number. Test measured metabolites against (a) a global acetylation summary, (b) histone acetylation features, and (c) biologically justified site-level acetylation features. Normalize/transform within assay as appropriate; do not compare raw scale magnitudes across assays. Adjust for available tumor purity, subtype, IDH status, and other prespecified covariates. Correct for multiple testing across the stated family of outcomes.

If confirmatory CPTAC files are available and pass the same harmonization checks, repeat the prespecified model independently rather than pooling first.

**Claim limit:** if TP53 acetyl-sites remain absent, this tests metabolism versus global/site-specific acetylation elsewhere in the proteome, not metabolism versus p53 acetylation.

**Deliverables:** reproducible model table, effect-size plots, and a discovery/confirmation comparison.

### Step 6 — Build RNA-based metabolic and p53-output scores

Use a prespecified compact gene set for acetyl-CoA supply/handling (for example `ACLY`, `ACSS2`, `PDHA1`, `CS`, and relevant transport/synthesis genes), alongside writer/eraser genes (`EP300`, `CREBBP`, `SIRT1`, `HDAC1`, `HDAC2`). Score p53 output in separate modules: acetylation-associated canonical targets and metabolic/stress targets. Analyze TP53-wild-type tumors separately for functional p53-output interpretation; retain mutant cases for genotype comparisons.

Calibrate transcript scores against metabolite data only when the samples are genuinely matched. ST005093/ST005089 and CPTAC are independent cohorts, so a correlation between cohort-level averages or IDH groups is not individual-level calibration. Prefer the matched CCLE samples or another verified paired cohort; otherwise label the transfer as exploratory and validate its direction in a separate cohort.

**Deliverables:** score definitions, per-sample score matrices, and calibration diagnostics.

### Step 7 — Test TP53 × IDH relationships in appropriate cohorts

Use harmonized mutation and clinical data to define the four TP53/IDH genotype groups. Run the interaction analysis in MSKCC only for outcomes it actually contains (currently clinical/genomic, without RNA-seq in the local archive). For RNA outcomes, use a cohort with confirmed expression data. Replicate in GLASS only after acquiring the relevant files and harmonizing longitudinal sample/timepoint identifiers.

Include purity and proliferation where available, check cell counts in all four groups, and report the interaction effect and uncertainty rather than relying only on a significance threshold. Treat cross-sectional results as association, not evidence that metabolites caused a mutation.

**Deliverables:** genotype-group counts, interaction plots, model tables, and replication note.

### Step 8 — Add anatomical/spatial context

Use the acquired Ivy GAP region-level FPKM data as the first anatomical analysis. Score the same metabolic and p53-output gene sets across its seven annotated tumor regions. This is region-level RNA evidence, not spatial metabolite measurement.

Then acquire the candidate Visium cohorts listed in the inventory. For each study, record sample diagnosis, patient, tissue preparation, platform, and accessions; check overlap among studies before pooling. Analyze each study separately first, and meta-analyze only compatible scores. Use cell-type deconvolution only after obtaining an appropriate tumor reference and confirming the input matrices and spatial metadata.

**Deliverables:** study-level sample index, region/spot score tables, spatial plots, and a cross-study comparability note.

### Step 9 — Keep optional analyses behind evidence gates

Only after the core analysis is reproducible should the project add genome-scale flux modelling, single-cell spatial deconvolution, SBS1 mutational signatures, extensive Visium integration, or experimental perturbations. These are valuable extensions, but they depend on extra datasets, annotations, or assumptions and should not delay the initial CPTAC/CCLE tests.

A causal claim that acetyl-CoA supply changes p53 acetylation requires direct paired measurement or an experiment. A suitable follow-up would measure acetyl-CoA and site-specific p53 acetylation in the same glioma model while perturbing `ACLY`/`ACSS2`, with total p53 and p53 target-gene readouts. Public expression or histone data alone cannot establish this mechanism.

### Step 10 — Write the results with the right claim boundaries

Report separately: (1) direct p53 acetylation detected/not detected, (2) global/histone acetylation associations, (3) metabolite or proxy associations, (4) predicted p53 pathway output, and (5) spatially inferred expression patterns. State that acetyl-CoA was not detected in the currently downloaded metabolomics features. Include all sample-count/version reconciliation, missingness, assay limitations, and cohort overlap decisions.

## Immediate next action

Complete **Steps 2 and 3** first: reconcile the CPTAC matched-case count and generate the feature/assay coverage table for CPTAC, Workbench, and newly acquired CCLE files. This determines which later analyses are directly measurable and prevents building models around an unmeasured acetyl-CoA feature or absent p53 site.

## Work split for Zaina and Asma

The split below assigns independent data tracks so each person can produce a reviewable result without waiting for the other. Both partners should use the same sample-ID rules, analysis specification, and shared results folder. Swap assignments if needed; the important part is keeping one owner per dataset and a joint review at each gate.

### Zaina — CPTAC and measured-PTM track

- Reconcile the local CPTAC acetylome–metabolome overlap, tumor/normal labels, aliquot mapping, and the reported 75-case matrix. Check whether confirmatory files are available and record their sample coverage.
- Produce the feature catalog for CPTAC and both Workbench matrices, including a confirmed statement that acetyl-CoA is absent from the currently downloaded metabolite features.
- Run the prespecified CPTAC metabolite-versus-global/histone-acetylation analyses. Keep the interpretation explicitly separate from direct TP53 acetylation.
- Prepare the CPTAC results table, QC summary, and figures for joint review.

**Zaina’s handoffs:** the locked CPTAC case manifest and feature dictionary to Asma before any pooled or cross-cohort analysis; the model table and figure set to both partners at the analysis gate.

### Asma — CCLE/DepMap and genotype/spatial-source track

- Acquire the CCLE Global Chromatin Profiling and CCLE metabolomics files. Confirm which cell lines overlap, whether acetyl-CoA is directly measured, and which histone marks/features are reported. Map names to DepMap ModelIDs and identify glioma/GBM cell lines.
- Make a compact DepMap file set for TP53/IDH mutation, expression, and dependency/drug-response context. Record release names and model coverage; do not treat overlapping CCLE/DepMap model records as independent samples.
- Audit the local MSKCC archive for TP53 and IDH genotype group counts and available outcomes. Check GLASS file availability and expression coverage; download only processed files needed for this project after signing into Synapse.
- Maintain the candidate Visium source table: sample counts, diagnosis, platform/tissue preparation, patient/sample identifiers, download size, and overlap across publications. Download files only after verifying which accessions and sample contents they contain.

**Asma’s handoffs:** CCLE/DepMap model map and assay-overlap table to Zaina before analysis; MSK/GLASS genotype table and Visium accession/overlap audit to both partners before modeling or spatial integration.

### Shared work and decisions

- **Kickoff (both, 60–90 minutes):** agree on the primary question, direct-versus-proxy evidence labels, covariates, and the shared file naming/sample-ID rules. Confirm these in the analysis specification before adding new features.
- **After the CPTAC and CCLE pilots (both):** decide whether a direct acetyl-CoA-to-histone association is testable in CCLE and whether the patient data support a global-acetylation association. A missing acetyl-CoA feature is a data limitation, not a negative biological result.
- **Before p53-output analysis (both):** approve the separate acetylation-associated and metabolic/stress target modules and the TP53-wild-type analysis subset.
- **Before spatial work (both):** include every verified, relevant Visium cohort while identifying duplicate patients/samples across studies. Keep incompatible platforms or diagnoses in separate strata rather than dropping them or pooling them without a documented harmonization rule.
- **Final review (both):** check sample counts, missingness, cohort overlap, multiple-testing correction, and claim boundaries; then write the results and limitations together.

## Suggested schedule from the current project state

| Project week | Zaina | Asma | Shared checkpoint |
|---|---|---|---|
| **Week 6** | Reconcile CPTAC case/sample mapping and current 75-case overlap; generate CPTAC/Workbench feature list. | Download or stage CCLE/DepMap source files; audit matched cell lines and assay coverage; record Synapse/Visium access status. | Freeze the primary outcome and data dictionary. Agree which counts are verified and which remain source-reported. |
| **Week 7** | Run CPTAC QC and prespecified metabolite-versus-histone/global acetylation models. | Run the CCLE matched-model metabolite-versus-histone pilot; flag whether acetyl-CoA is truly measured. | Gate 1: decide whether the direct substrate hypothesis is testable in either cohort. |
| **Week 8** | Build and document the separate p53 output gene modules; score available expression data where a validated matrix exists. | Build TP53 × IDH genotype counts from MSKCC and identify which GLASS data are available for replication. | Gate 2: approve the readout and decide whether the RNA arm can be run with available cohorts. |
| **Week 9** | Analyze Ivy GAP region-level scores and compare with bulk cohort signatures. | Complete GLASS metadata harmonization and the Visium accession/sample-overlap audit. | Review whether each result is measured, inferred, or only a proxy; stop unsupported comparisons. |
| **Week 10** | Support compatible Visium processing and check transfer of the prespecified scores. | Acquire all verified, relevant, nonredundant Visium cohorts and produce per-study sample metadata / input matrices. | Gate 3: process every eligible cohort; keep cohorts separate wherever sample metadata, references, or file formats are not comparable. |
| **Week 11** | Consolidate CPTAC/Workbench results and limitations. | Consolidate CCLE/DepMap, genotype, and spatial results and limitations. | Jointly interpret, write figures/captions, and choose any justified follow-up experiment. |

This is a proposed working schedule, not a promise that Synapse approvals, large Visium downloads, or missing expression data will resolve on a particular week. If a source is delayed, continue the independent CPTAC/CCLE work and record the blocked component without changing the scientific claim.

## Shared folder convention

Keep the existing raw and matrix files under `week5/data/` and `week5/matrices/`. Add new source files in study-specific subfolders, retain the original filenames, and update `week5/dataset_inventory.csv` plus `week5/data_file_manifest.csv` when files are acquired. Put analysis outputs in a new `week6_analysis/` folder with separate `zaina/`, `asma/`, and `joint/` subfolders so intermediate work remains attributable and final shared outputs are easy to identify.

## One-week midterm sprint

**Target:** have a presentation-ready interim result by Sunday, October 11, 2026, assuming the midterm is during the week of October 12. This sprint completes the project's foundation and two preliminary analysis tracks; it does not claim that the full study is complete. The full Visium integration, GLASS replication, flux modelling, and causal testing remain later work.

### What “halfway” means for this midterm

By the presentation, aim to have:

1. A locked research question and evidence framework that distinguishes direct p53 acetylation from histone/global acetylation and RNA-based p53 output.
2. A reconciled CPTAC sample/feature audit, including the current 75-case overlap, no TP53 acetyl-peptide detected in the scan, and no acetyl-CoA feature in the downloaded metabolomics.
3. One preliminary CPTAC analysis of metabolite features versus global/histone acetylation, with sample count, methods, effect sizes, and limitations.
4. A CCLE/DepMap coverage result: whether CCLE metabolomics and global histone profiling overlap in glioma models and whether acetyl-CoA is a measured feature. If files cannot be acquired in time, present the verified source inventory and access/coverage status rather than an unfinished or assumed analysis.
5. A clear next-phase plan for p53 transcriptional output, TP53 × IDH, GLASS, Ivy GAP, and Visium.

### Daily work split

| Date | Zaina | Asma | End-of-day handoff |
|---|---|---|---|
| **Mon Oct 5** | Freeze the primary question and audit the CPTAC case map, 75-case overlap, peptide result, and feature names. | Open the CCLE/DepMap source pages; identify the exact Global Chromatin Profiling and metabolomics files, glioma model IDs, and access steps. | Shared one-page scope and a short verified/unverified fact list. |
| **Tue Oct 6** | Finalize CPTAC QC tables: per-assay sample counts, missingness, feature definitions, and covariates available. | Acquire the CCLE files if directly available; map CCLE names to DepMap ModelIDs and calculate overlap among assays and glioma models. | Freeze source versions, samples, and a feature dictionary; flag any unavailable files immediately. |
| **Wed Oct 7** | Run the prespecified exploratory CPTAC metabolite-versus-histone/global acetylation analysis. Report effect sizes and uncertainty; avoid calling it p53 acetylation. | Check whether acetyl-CoA is present in CCLE metabolomics; if matched models are sufficient, run a small metabolite-versus-histone acetylation pilot. | Two analysis tables and one clear figure per track, or a documented no-data result for CCLE. |
| **Thu Oct 8** | Draft the p53 evidence diagram and define separate p53-output gene modules for the later RNA stage. | Audit MSKCC TP53 × IDH group counts, GLASS expression/access status, Ivy GAP availability, and Visium source overlap. Do not start multi-gigabyte Visium downloads this week. | A next-phase dataset/access table and a list of likely audience questions. |
| **Fri Oct 9** | Draft the methods/results slides for CPTAC and the current PDC245 TP53 peptide finding. | Draft CCLE/DepMap slide and a concise cohort/next-steps slide. | First complete 5-minute deck; remove any claim not supported by the available files. |
| **Sat Oct 10** | Check numbers, methods, and figure labels; prepare answers about PDC sample counts and missing acetyl-CoA/TP53 peptide. | Check access, assay-overlap, and model-count statements; prepare answers about cell-line versus patient data and spatial limitations. | Joint rehearsal with a timer; shorten to five minutes. |
| **Sun Oct 11** | Final content check. | Final content check. | Final deck and speaker notes ready for the midterm week. |

**Daily coordination:** send each other a short end-of-day note with (a) files changed or added, (b) verified counts, (c) unresolved issues, and (d) the next handoff. Keep credentials out of shared notes; if GLASS requires sign-in, Asma should download only the needed processed files locally and record filenames/versions.

### Five-minute presentation structure

Plan for five slides, about one minute each. If both partners present, aim for roughly 2.5 minutes per person.

1. **Question and motivation (0:00–0:50):** how glioma metabolic state may relate to p53 acetylation and p53 output; clearly distinguish acetylation from TP53 mutation.
2. **Data and direct-measurement check (0:50–1:50):** CPTAC PDC000245 search found no TP53 acetyl-peptide in the scanned PSMs; histone acetyl-peptides are available as a proxy. The current matched matrix has 75 cases; acetyl-CoA is not a measured feature in the downloaded CPTAC/Workbench data.
3. **Preliminary result (1:50–2:50):** show the CPTAC pilot and its uncertainty. If the model is not complete or is underpowered, show the analysis design and QC instead of implying a biological result.
4. **Independent model-system check (2:50–3:50):** show CCLE/DepMap assay overlap and the pilot result, or report exactly which files/coverage are still unavailable.
5. **Interpretation and next steps (3:50–5:00):** state what the data can support now, then outline RNA p53-output scoring, TP53 × IDH analysis, GLASS/Ivy GAP, and Visium as the next phase.

### Five-minute question preparation

Each partner should be ready to answer these briefly:

- **Did you measure p53 acetylation directly?** Not in the current CPTAC scan: no TP53 acetyl-peptide was detected. Histone/global acetylation is a proxy and does not establish p53 acetylation.
- **Did you measure acetyl-CoA?** It is absent from the currently downloaded CPTAC and Workbench metabolite feature lists. Check CCLE before making a statement about that dataset.
- **Why use a histone proxy?** Histones are acetylated and report chromatin acetylation context, but they are not p53; the proxy is useful for a pilot, with that limit stated.
- **Can you say metabolism causes p53 acetylation?** No. These are observational data. Direct paired measurement and a perturbation experiment would be needed for causality.
- **Why include CCLE/DepMap?** They add cell-line molecular, histone, and functional context, but overlap in models and do not replace patient-tumor evidence.
- **What is the biggest limitation?** The direct TP53 acetylation site and acetyl-CoA measurements are not present in the files currently downloaded; several planned cohorts also remain to be harmonized or acquired.
- **What happens next?** Validate the CPTAC result, complete the CCLE check, then add p53-output, genotype, longitudinal, and spatial analyses in separate, harmonized cohorts.

### Midterm go/no-go

Proceed to the broader p53-output and cohort-integration stage only after both partners have: (1) frozen the sample/feature counts, (2) reproduced the preliminary result from source files, and (3) agreed on wording that does not equate histone acetylation with p53 acetylation. If the CCLE assays do not overlap or acetyl-CoA is absent, report that clearly and continue with the patient-cohort analyses using measured proxies without relabeling them as acetyl-CoA.
