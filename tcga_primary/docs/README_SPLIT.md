# Two-person split — p53 / glioma project

Two tracks, one script each, about four and a half working days each. The split
is **by data source**, so neither of you ever waits on the other for a file and
neither of you downloads the same thing twice.

| | Track A — Tumour cohorts | Track B — Measured acetylation & models |
|---|---|---|
| **Script** | `track_a_tumour_cohorts.py` | `track_b_models.py` |
| **Data** | TCGA (cBioPortal), TCGA 450k methylation, GLASS (Synapse) | CPTAC GBM (LinkedOmics), DepMap, GEO |
| **Analyses** | Part 1 discovery · Part 1b route test · Part 4 survival | Part 1 replication · acetylation mediation · Part 2 HDACi · Part 3 perturbation |
| **Effort** | ~4.5 days | ~4.5 days |
| **Role** | the **critical path** — the primary result | the **independent check** — replication and mechanism |

This maps roughly onto your existing split: Track B is close to Zaina's CPTAC
and measured-PTM track plus DepMap. Swap if you prefer — the only thing that
matters is **one owner per dataset**, so nobody is half-reconciling someone
else's sample IDs.

---

## Before either of you starts: the contract hash

Both scripts print a **CONTRACT HASH** at startup. It fingerprints the gene
modules, the scoring method, the *TP53*-wild-type restriction, the error type
and the multiple-testing rule.

```
  CONTRACT HASH: 957cbb7d6fed
```

**Check that both of your scripts print the same hash before either of you
reports a number.** If they differ, one file has been edited and your scores
are not comparable — which would quietly invalidate the replication, the one
thing this whole split exists to produce. Reconcile first.

Do not edit the gene module lists. If you think one needs changing, change it
in *both* files, together, and re-check the hash.

---

## Run the self-test first, both of you

```bash
pip install pandas numpy scipy statsmodels matplotlib
pip install lifelines          # Track A only; Part 4 falls back without it

python3 track_a_tumour_cohorts.py selftest --outdir selftest_out   # Track A
python3 track_b_models.py        selftest --outdir selftest_out    # Track B
```

Under a minute, no downloads. Each runs on synthetic data with a **known
planted effect** and a **known planted null**.

**Track A must print:**
```
part1  TRUE     -> VERDICT: PASS
part1  NULL     -> VERDICT: FAIL
part1b ROUTE A  -> ROUTE A SURVIVES
part1b ROUTE B  -> ROUTE B
```

**Track B must print:**
```
replicate -> VERDICT: PASS
part2     -> VERDICT: PASS
part3     -> VERDICT: PASS
```

If a planted null passes, or Part 1b cannot tell the two planted routes apart,
stop — something is wrong and real results would not be trustworthy.

---

# TRACK A — Tumour cohorts

**You own the primary result.** Everything in the project is motivated by
Part 1, so run it first and tell your partner the verdict the same day.

### Downloads

| File | Where |
|---|---|
| `lgggbm_tcga_pub.tar.gz` (~400 MB) — expression, mutations, clinical, subtypes | `https://cbioportal-datahub.s3.amazonaws.com/lgggbm_tcga_pub.tar.gz` |
| TCGA GBMLGG 450k methylation (Part 1b Test 2, optional) | UCSC Xena or GDC |
| GLASS clinical, variants, sample/timepoint map, expression | `synapse.org/glass` |

From the tarball you need `data_mrna_seq_v2_rsem.txt` (or
`data_RNA_Seq_v2_expression_median.txt`), `data_mutations.txt`,
`data_clinical_patient.txt` and `data_clinical_sample.txt`. Exact filenames
vary by release and do not matter — the script detects orientation, delimiter
and identifier format itself.

### Day by day

**Day 1 — Part 1 on TCGA. The primary result.**
```bash
python3 track_a_tumour_cohorts.py part1 \
    --expression  lgggbm_tcga_pub/data_mrna_seq_v2_rsem.txt \
    --mutations   lgggbm_tcga_pub/data_mutations.txt \
    --clinical    lgggbm_tcga_pub/data_clinical_patient.txt \
    --cohort-name TCGA_GBMLGG --outdir results/part1_tcga
```
Quote **gate P1.2**, the IDH × module interaction. That term *is* the
selective-loss claim. "Canonical is significant and metabolic is not" is not
evidence that they differ.

**Day 2 — Part 1b. Which route does IDH use?**
```bash
python3 track_a_tumour_cohorts.py part1b \
    --expression  lgggbm_tcga_pub/data_mrna_seq_v2_rsem.txt \
    --mutations   lgggbm_tcga_pub/data_mutations.txt \
    --clinical    lgggbm_tcga_pub/data_clinical_patient.txt \
    --subtypes    lgggbm_tcga_pub/data_clinical_sample.txt \
    --methylation TCGA_GBMLGG_methylation_450k.txt \
    --outdir      results/part1b
```
Test 1, the G-CIMP-high versus G-CIMP-low comparison, is the decisive one and
needs only the subtype labels. **Check the G-CIMP-low count first** — it is a
small subset, and under about 10 IDH-mutant *TP53*-wild-type tumours you report
counts rather than a conclusion. Test 2 is skipped cleanly if you omit
`--methylation`, so you can run Test 1 the same afternoon.

**Day 3 — Part 4. Outcome within IDH strata.** Same files as Day 1.
```bash
python3 track_a_tumour_cohorts.py part4 \
    --expression lgggbm_tcga_pub/data_mrna_seq_v2_rsem.txt \
    --mutations  lgggbm_tcga_pub/data_mutations.txt \
    --clinical   lgggbm_tcga_pub/data_clinical_patient.txt \
    --outdir     results/part4
```

**Days 4–4.5 — GLASS.** First compute the one number that decides whether this
replication is possible: patients with expression **and** known *TP53* status
**and** known *IDH* status. Under about 150 and you report it as descriptive.
Then run `part1` on it with `--cohort-name GLASS`.

---

# TRACK B — Measured acetylation and model systems

**You own the independent check.** Your replication is what turns Track A's
finding from one cohort into a result.

### Downloads

| File | Where |
|---|---|
| CPTAC GBM RNA-seq, mutations, clinical, acetylome | `https://www.linkedomics.org/data_download/CPTAC-GBM/` — no login |
| `OmicsExpressionProteinCodingGenesTPMLogp1.csv` (~400 MB) | `depmap.org/portal/data_page/` |
| `OmicsSomaticMutations.csv`, `Model.csv` | same |
| PRISM Repurposing drug-sensitivity AUC matrix | same |
| A GEO perturbation series — `GSE105447` is confirmed to exist | GEO |

### Day by day

**Day 1 — the replication, and run it BLIND.**
```bash
python3 track_b_models.py replicate \
    --expression  HS_CPTAC_GBM_rnaseq.cct \
    --mutations   HS_CPTAC_GBM_mutations.cbt \
    --clinical    HS_CPTAC_GBM_CLI.tsi \
    --cohort-name CPTAC_GBM --outdir results/replicate
```
**Do not ask your partner for Track A's effect size before you run this.** Ask
only whether Part 1 passed, so you know whether to continue. A replication run
knowing the number is worth much less, and you cannot un-know it.

Expect this to be underpowered — CPTAC GBM is glioblastoma, so IDH-mutant cases
are few. Report the IDH-mutant count prominently. **Direction matters more than
significance here.**

**Day 2 — the acetylation mediation.** You hold the only data where acetylation
is actually measured rather than inferred.
```bash
python3 track_b_models.py mediation \
    --expression HS_CPTAC_GBM_rnaseq.cct \
    --mutations  HS_CPTAC_GBM_mutations.cbt \
    --acetylome  HS_CPTAC_GBM_acetylome_mssm_site.cct \
    --outdir     results/mediation
```
This also re-runs the **TP53 site check** across the acetylome. Expect zero —
13,556 sites across 99 tumours produced none. If any appear, that is a direct
measurement and it changes the whole project; tell your partner that day.

**Day 3 — Part 2, the HDAC-inhibitor test.**
```bash
python3 track_b_models.py part2 \
    --expression  OmicsExpressionProteinCodingGenesTPMLogp1.csv \
    --mutations   OmicsSomaticMutations.csv \
    --drug        PRISM_Repurposing_AUC.csv \
    --sample-info Model.csv \
    --drug-metric auc --outdir results/part2
```
Gates D3 and D4 are the ones that matter. If either fails, the HDAC-inhibitor
targeting argument comes out of the project's clinical rationale.

**Days 4–4.5 — Part 3, the perturbation reanalysis.** Most of this is finding
and curating the series, not running it. You need the processed expression
matrix from the GEO supplementary files plus a two-column design table:
```
sample      group
GSM1234567  vehicle
GSM1234568  IDHi
```
```bash
python3 track_b_models.py part3 \
    --expression GSE105447_processed.txt --design my_design.tsv \
    --reference-group vehicle --outdir results/part3_GSE105447
```

---

## The four handoffs

**1. Day 1, Track A → Track B: the verdict only.** "Part 1 passed" or "Part 1
failed". Not the effect size. If it failed, Track B stops the replication and
you both rethink before spending four more days.

**2. Day 2, Track B → Track A: the TP53 site check.** Zero sites, or not. This
decides whether every acetylation claim in the paper stays an inference.

**3. Day 2, Track A → Track B: the route verdict.** Route A, Route B or mixed.
It changes how Track B's mediation result is interpreted, and if Route B wins
it changes Part 2 from a live question to a lower priority, since the implied
drug class moves to demethylating agents.

**4. End of week: compare and pool.** Check the contract hashes match. Put
Track A's TCGA result and Track B's CPTAC result side by side with their sample
sizes and effect directions. **Do not pool them into one p-value** — report
them as discovery and replication.

---

## What each of you ends up with

Both scripts write the same four file types per analysis:

```
<name>_results.csv   every model: effect, robust SE, p, BH-corrected q
<name>_gate.json     the gate verdict, machine-readable
<name>_figure.png    the figure
trackX_<name>_log.txt  the full run log, including every decision made
```

Keep the logs. They record which genes were found, which were missing, which
covariates were available and every sample count — which is exactly what you
will be asked about and exactly what nobody remembers three weeks later.

---

## Three things that will go wrong, and what to do

**Sample identifiers don't match between files.** The commonest failure. Both
scripts stop with "fewer than N samples overlap — the two files are probably
keyed on different identifier formats". TCGA barcodes vary in length between
files and the script trims them to the patient stem; DepMap uses `ACH-xxxxxx`
while older CCLE files use cell-line names. Map one to the other through the
sample-info file.

**A gene module comes back incomplete.** The log prints exactly which genes
were found and which were missing for every module. A module missing two of six
genes is still usable but should be reported. A module missing most of its
genes means the expression file uses different identifiers — Ensembl IDs rather
than symbols, most likely.

**Part 4 complains about `lifelines`.** It falls back to an unadjusted
median-split log-rank test and labels every result as such. Install `lifelines`
for the covariate-adjusted Cox version if you can; if not, report the weaker
test honestly rather than dropping Part 4.
