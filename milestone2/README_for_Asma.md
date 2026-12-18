# Final project scripts (contract v2)

Gene lists are locked in `gene_sets_v2.json` (hash **51d6d7c4d5b6**). The script loads them from that file; do not type gene lists by hand.

## 1. Main TCGA model (Part 1) with the locked gene lists
Put `gene_sets_v2.json` in the same folder as `track_b_models_v2.py` (or set `GENE_SETS_JSON=/path/to/gene_sets_v2.json`).

```bash
python3 track_b_models_v2.py selftest --outdir selftest_v2      # check: prints CONTRACT HASH 51d6d7c4d5b6
python3 track_b_models_v2.py replicate \
    --expression <TCGA RNA, genes x samples> \
    --mutations  <TCGA MAF or mutation table> \
    --clinical   <TCGA clinical table> \
    --cohort-name TCGA_GBMLGG --outdir results_v2/tcga
```
The log should say `sign-flipped ['SLC7A11']` and `5/5` metabolic genes (TIGAR found).
Send back: n TP53-wt, n IDH-mutant, canonical / metabolic / contrast estimates with p-values, and the hash line.
(The exit code encodes the gate verdict, so a non-zero exit is not an error.)

## 2. WHO 2021 subtypes
Use the IDH/codel subtype column in the cBioPortal `lgggbm_tcga_pub` sample file
(IDHwt / IDHmut-codel / IDHmut-non-codel). Count tumours per subtype, then run the
same model within astrocytoma (IDHmut-non-codel vs IDHwt) and oligodendroglioma (IDHmut-codel vs IDHwt).

## 3. GSEA
```bash
pip install gseapy==1.3.1
python3 analyze_gsea_idh_tp53wt.py <TCGA RSEM log2 matrix> tcga_p53_idh_table_with_clinical.csv out_gsea/
```
Needs `h.all.v7.0.symbols.gmt` at `resources/` relative to where you run it (or edit the path in the script). Uses ~5 GB RAM.
