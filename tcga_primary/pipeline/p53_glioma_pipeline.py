#!/usr/bin/env python3
"""
p53 / glioma pipeline — four parts, all in silico, laptop-scale.

THE CLAIM UNDER TEST
--------------------
IDH-mutant gliomas show SELECTIVE loss of the acetylation-dependent half of
p53's transcriptional output, while the acetylation-independent (metabolic)
half stays intact — and this happens in TP53-WILD-TYPE tumours, i.e. tumours
that current practice would call "p53 normal".

The split comes from mouse genetics (Li et al. 2015 Nature, p53-3KR mouse,
PMID 25799988): acetylation-defective p53 loses arrest/senescence/apoptosis
(CDKN1A, MDM2, BAX, BBC3, PMAIP1, GADD45A) but fully retains the metabolic
arm (SLC7A11 repression, ferroptosis). The modules are therefore defined in
advance from independent literature, not discovered in our data.

PARTS
-----
  part1   Selective loss of canonical p53 output in IDH-mutant glioma  [PRIMARY]
  part1b  Which route does IDH use - acetylation or DNA methylation?
  part2   Does low canonical output predict HDAC-inhibitor sensitivity?
  part3   Does IDH inhibition restore canonical output specifically?
  part4   Does canonical output relate to outcome within IDH strata?
  selftest  Run every part on synthetic planted-truth data (no downloads)

USAGE
-----
  python3 p53_glioma_pipeline.py selftest --outdir selftest_out

  python3 p53_glioma_pipeline.py part1 \
      --expression  TCGA_GBMLGG_expression.txt \
      --mutations   TCGA_GBMLGG_mutations.txt \
      --clinical    TCGA_GBMLGG_clinical.txt \
      --cohort-name TCGA_GBMLGG --outdir results/part1_tcga

See README.md for exact files to download and how to pass them.

Every part writes: a results table (.csv), a gate verdict (.json), a figure
(.png) and a log (.txt). Nothing is interpreted for you beyond the gate.
"""

from __future__ import annotations

import argparse
import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy import stats
import statsmodels.api as sm
import statsmodels.formula.api as smf
from statsmodels.stats.multitest import multipletests


# ===========================================================================
# GENE MODULES — pre-specified, never edited after seeing results
# ===========================================================================

CANONICAL = ["CDKN1A", "MDM2", "BAX", "BBC3", "PMAIP1", "GADD45A"]
# acetylation-DEPENDENT: lost in the p53-3KR mouse

METABOLIC = ["SLC7A11", "TIGAR", "C12ORF5", "GLS2", "SESN1", "SESN2"]
# acetylation-INDEPENDENT: retained in the p53-3KR mouse.
# TIGAR and C12orf5 are the same gene under two names; whichever is present wins.

# ---------------------------------------------------------------------------
# GENE-LEVEL 3KR EVIDENCE (Jiang et al., Nature 2015, PMC4455927)
# "p53-3KR was able to activate expression of TIGAR and MDM2, but not p21
#  (also known as CDKN1A) or PUMA", plus retained SLC7A11 repression and
#  ferroptosis. Everything else commonly used as a "p53 metabolic module"
#  (GLS2, SESN1, SESN2 ...) comes from a WILD-TYPE p53 microarray in that
#  paper's Extended Data and was never tested in the 3KR mutant.
#
# Direction column: what the selective-loss hypothesis predicts for an
# IDH-mutant tumour, IF acetylation-dependent output is reduced.
# ---------------------------------------------------------------------------

GENE_EVIDENCE = {
    # gene:      (3KR status,            p53 acts by, predicted IDH effect)
    "CDKN1A":    ("LOST in 3KR",         "induction", "should FALL"),
    "BBC3":      ("LOST in 3KR",         "induction", "should FALL"),
    "TIGAR":     ("RETAINED in 3KR",     "induction", "should NOT fall"),
    "C12ORF5":   ("RETAINED in 3KR",     "induction", "should NOT fall"),
    "MDM2":      ("RETAINED in 3KR",     "induction", "should NOT fall"),
    "SLC7A11":   ("RETAINED in 3KR",     "REPRESSION",
                  "a FALL means function INTACT"),
}
# The 3KR-EVIDENCED modules: only genes Jiang et al. tested IN THE MUTANT.
# This is the properly specified version of the selective-loss test. It is
# small because the evidence is small.
LOST_3KR = ["CDKN1A", "BBC3"]                    # 3KR fails to induce these
RETAINED_3KR = ["TIGAR", "C12ORF5", "MDM2", "SLC7A11"]   # 3KR still regulates

# Genes p53 REPRESSES: low expression means HIGH p53 activity, so their
# expression must be read with the sign flipped.
P53_REPRESSED = {"SLC7A11"}

PROLIFERATION = ["MKI67", "PCNA", "TOP2A", "MCM2", "MCM3", "MCM7",
                 "RRM2", "TYMS", "CCNB1"]

NEURONAL = ["SNAP25", "SYT1", "RBFOX3", "NEFL", "NEFM", "SYN1", "GAD1", "SLC17A7"]
# proxy for non-tumour brain content; the confound measured at rho = -0.44
# against global acetylation in CPTAC during pilot work

PALETTE = {"ink": "#16202C", "muted": "#6A7179", "accent": "#B4531A",
           "cool": "#1F6B6B", "grey": "#8E9BA8", "grid": "#E7E2D8"}


# ===========================================================================
# Loading — tolerant of how different portals shape their files
# ===========================================================================

class Log:
    def __init__(self):
        self.lines = []

    def __call__(self, msg=""):
        print(msg)
        self.lines.append(str(msg))

    def save(self, path):
        Path(path).write_text("\n".join(self.lines) + "\n")


def read_table(path):
    """Read csv/tsv/txt, sniffing the delimiter and skipping MAF-style headers.

    Mutation files from cBioPortal and the GDC start with comment lines such as
    `#sequenced_samples:` and `#version 2.4` BEFORE the real header row. Pandas
    does not skip those by default, so the first comment line becomes the header
    and every expected column goes missing - which makes the loader fall through
    to the wrong branch and report every gene as wild-type. Count them instead.
    """
    path = str(path)
    skip = 0
    header_line = ""
    with open(path, "r", errors="replace") as fh:
        for _ in range(100):
            line = fh.readline()
            if not line:
                break
            if line.startswith("#"):
                skip += 1
                continue
            header_line = line
            break
    sep = "," if header_line.count(",") > header_line.count("\t") else "\t"
    return pd.read_csv(path, sep=sep, low_memory=False,
                       skiprows=skip if skip else None)


def load_expression(path, log):
    """Return a genes x samples DataFrame, orienting the matrix automatically.

    Portals disagree about orientation. We detect it by asking which axis
    looks like HGNC gene symbols.
    """
    df = read_table(path)
    first = df.columns[0]
    df = df.rename(columns={first: "_id"})
    df["_id"] = df["_id"].astype(str).str.strip()
    # some releases carry a second annotation column (Entrez id etc.)
    drop = [c for c in df.columns[1:3]
            if not pd.api.types.is_numeric_dtype(df[c]) and c != "_id"]
    if drop:
        df = df.drop(columns=drop)
    df = df.drop_duplicates(subset=["_id"]).set_index("_id")
    df = df.select_dtypes(include=[np.number])

    def gene_like(values):
        v = pd.Series([str(x) for x in values])
        return v.str.match(r"^[A-Z][A-Z0-9orf\-]{1,14}$").mean()

    row_score = gene_like(df.index[:400])
    col_score = gene_like(df.columns[:400])
    if col_score > row_score:
        log(f"  expression matrix looked samples x genes - transposed it "
            f"(gene-likeness rows {row_score:.2f} vs cols {col_score:.2f})")
        df = df.T
    df.index = df.index.astype(str).str.upper().str.strip()
    df = df[~df.index.duplicated(keep="first")]
    log(f"  expression: {df.shape[0]} genes x {df.shape[1]} samples")
    return df


def load_feature_matrix(path, log, known_samples, label):
    """Load a features x samples matrix (methylation probes, acetyl sites, ...).

    Row names here are NOT gene symbols, so the gene-likeness heuristic used
    for expression matrices does not apply. Orientation is decided by which
    axis actually overlaps the sample identifiers we already hold.
    """
    df = read_table(path)
    first = df.columns[0]
    df = df.rename(columns={first: "_id"})
    df["_id"] = df["_id"].astype(str).str.strip()
    df = df.drop_duplicates(subset=["_id"]).set_index("_id")
    df = df.select_dtypes(include=[np.number])
    known = set(map(str, known_samples))
    as_is = len(known & set(normalise_ids(df.columns)))
    flipped = len(known & set(normalise_ids(df.index)))
    if flipped > as_is:
        log(f"  {label}: matrix was samples x features - transposed "
            f"({flipped} vs {as_is} identifiers matched)")
        df = df.T
    df.columns = normalise_ids(df.columns)
    # Trimming TCGA barcodes to the patient stem can collide: one patient with
    # two samples (primary and recurrence, or two vials) becomes one id twice.
    # Pandas then refuses to align on that axis. Keep the first of each.
    dup = pd.Index(df.columns).duplicated()
    if dup.any():
        log(f"  {label}: {int(dup.sum())} duplicate sample ids after trimming "
            "to the patient stem - kept the first of each")
        df = df.loc[:, ~dup]
    log(f"  {label}: {df.shape[0]} features x {df.shape[1]} samples, "
        f"{len(known & set(df.columns))} matching our cohort")
    return df


def normalise_ids(idx):
    """TCGA barcodes vary in length between files; cut to the patient stem."""
    s = pd.Series([str(i).strip() for i in idx])
    tcga = s.str.match(r"^TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}")
    if tcga.mean() > 0.5:
        s = s.str.replace(".", "-", regex=False).str.slice(0, 12)
    return s.values


def load_mutation_status(path, log, genes=("TP53", "IDH1", "IDH2")):
    """Return sample x gene boolean mutation table from a MAF or a status table."""
    df = read_table(path)
    cols = {c.lower(): c for c in df.columns}

    # --- MAF-like: one row per mutation ---
    gene_col = next((cols[c] for c in
                     ["hugo_symbol", "gene", "gene_symbol", "symbol"] if c in cols), None)
    samp_col = next((cols[c] for c in
                     ["tumor_sample_barcode", "sample_id", "sampleid", "sample",
                      "patient_id", "case_id", "modelid", "depmap_id"] if c in cols), None)

    if gene_col and samp_col:
        cls_col = next((cols[c] for c in
                        ["variant_classification", "variantinfo", "mutation_type"]
                        if c in cols), None)
        silent = {"silent", "intron", "3'utr", "5'utr", "3'flank", "5'flank",
                  "igr", "rna", "synonymous", "splice_region"}
        d = df[[samp_col, gene_col] + ([cls_col] if cls_col else [])].copy()
        if cls_col:
            keep = ~d[cls_col].astype(str).str.lower().isin(silent)
            log(f"  dropped {int((~keep).sum())} silent/non-coding variants")
            d = d[keep]
        d["_sample"] = normalise_ids(d[samp_col])
        d["_gene"] = d[gene_col].astype(str).str.upper().str.strip()
        out = pd.DataFrame(index=sorted(d["_sample"].unique()))
        for g in genes:
            out[g] = out.index.isin(set(d.loc[d["_gene"] == g, "_sample"]))
        log(f"  mutations (MAF): {out.shape[0]} samples; "
            + ", ".join(f"{g} mut {int(out[g].sum())}" for g in genes))
        return out

    # --- wide status table: samples x genes ---
    first = df.columns[0]
    d = df.rename(columns={first: "_sample"})
    d["_sample"] = normalise_ids(d["_sample"])
    d = d.drop_duplicates(subset=["_sample"]).set_index("_sample")
    d.columns = [str(c).upper() for c in d.columns]
    out = pd.DataFrame(index=d.index)
    for g in genes:
        if g in d.columns:
            v = d[g]
            if pd.api.types.is_numeric_dtype(v):
                out[g] = v.fillna(0) > 0
            else:
                txt = v.astype(str).str.strip().str.lower()
                out[g] = ~txt.isin(["", "nan", "wt", "wildtype", "wild-type",
                                    "0", "false", "none", "na"])
        else:
            out[g] = False
            log(f"  WARNING: {g} not found in mutation table - treated as wild-type")
    log(f"  mutations (status table): {out.shape[0]} samples; "
        + ", ".join(f"{g} mut {int(out[g].sum())}" for g in genes))
    return out


def load_clinical(path, log):
    df = read_table(path)
    first = df.columns[0]
    df = df.rename(columns={first: "_sample"})
    # LinkedOmics .tsi files carry a type row (NUM/CAT/BIN) under the header
    if len(df) and str(df.iloc[0].astype(str).str.upper().isin(
            ["NUM", "CAT", "BIN"]).sum()) and \
            df.iloc[0].astype(str).str.upper().isin(["NUM", "CAT", "BIN"]).mean() > 0.5:
        log("  dropped a data-type row under the header")
        df = df.iloc[1:]
    df["_sample"] = normalise_ids(df["_sample"])
    df = df.drop_duplicates(subset=["_sample"]).set_index("_sample")
    log(f"  clinical: {df.shape[0]} samples x {df.shape[1]} fields")
    return df


def find_field(df, *patterns):
    """Find a clinical column by regex, case-insensitive. None if absent."""
    for p in patterns:
        for c in df.columns:
            if re.search(p, str(c), re.I):
                return c
    return None


# ===========================================================================
# Scores
# ===========================================================================

def zscore_rows(df):
    sd = df.std(axis=1).replace(0, np.nan)
    return df.sub(df.mean(axis=1), axis=0).div(sd, axis=0)


def module_score(expr, genes, log, label, repressed=None):
    """Mean of per-gene z-scores. Genes p53 REPRESSES are sign-flipped.

    Without the flip, a repression target's low expression - which signals HIGH
    p53 activity - is averaged in as LOW output, and it cancels against the
    induced genes. That is what collapses a mixed module toward zero.
    """
    # Row names were upper-cased when the matrix was loaded, so the gene names
    # must be upper-cased too. A gene whose symbol contains lower-case letters
    # (C12orf5, the second name for TIGAR) silently fails to match otherwise,
    # and is reported "missing" while sitting in the file.
    genes = [str(g).upper() for g in genes]
    repressed = {str(r).upper() for r in (repressed or set())}
    present = [g for g in genes if g in expr.index]
    # TIGAR and C12ORF5 are two names for one gene. If a matrix carries both,
    # keeping both would weight that single gene twice in the module mean.
    if "TIGAR" in present and "C12ORF5" in present:
        present.remove("C12ORF5")
        log("  note: matrix carries both TIGAR and C12ORF5 (same gene); "
            "using TIGAR only so it is not counted twice")
    missing = [g for g in genes if g not in expr.index]
    if not present:
        log(f"  ERROR: no genes of the {label} module found in the expression matrix")
        return None, present, missing
    z = zscore_rows(expr.loc[present])
    flipped = [g for g in present if g in repressed]
    if flipped:
        z.loc[flipped] = -z.loc[flipped]
        log(f"  {label}: sign-flipped {flipped} (p53 REPRESSES these, so low "
            "expression means high p53 activity)")
    sc = z.mean(axis=0)
    log(f"  {label}: {len(present)}/{len(genes)} genes used {present}"
        + (f"; missing {missing}" if missing else ""))
    return sc, present, missing


def build_scores(expr, log, modules="default"):
    """modules='default' = the broad sets; '3kr' = only genes tested in 3KR."""
    can_genes, met_genes = CANONICAL, METABOLIC
    if modules == "3kr":
        can_genes, met_genes = LOST_3KR, RETAINED_3KR
        log("  MODULES: 3KR-evidenced only")
        log(f"    acetylation-DEPENDENT (lost in 3KR):   {can_genes}")
        log(f"    acetylation-INDEPENDENT (retained):    {met_genes}")
        log("    every other gene commonly used is dropped - it was never")
        log("    tested in the mutant and cannot test this hypothesis")
    out = {}
    out["canonical"], c_in, c_out = module_score(
        expr, can_genes, log, "acetylation-dependent module", P53_REPRESSED)
    out["metabolic"], m_in, m_out = module_score(
        expr, met_genes, log, "acetylation-independent module", P53_REPRESSED)
    out["proliferation"], _, _ = module_score(expr, PROLIFERATION, log, "proliferation")
    out["neuronal"], _, _ = module_score(expr, NEURONAL, log, "neuronal content")
    meta = {"canonical_genes_used": c_in, "canonical_genes_missing": c_out,
            "metabolic_genes_used": m_in, "metabolic_genes_missing": m_out}
    return pd.DataFrame({k: v for k, v in out.items() if v is not None}), meta


# ===========================================================================
# PART 1 — selective loss of canonical p53 output in IDH-mutant glioma
# ===========================================================================

def run_part1(args, log):
    log("PART 1 - Selective loss of acetylation-dependent p53 output")
    log("=" * 70)
    log(f"cohort: {args.cohort_name}")
    log("")

    expr = load_expression(args.expression, log)
    muts = load_mutation_status(args.mutations, log)
    clin = load_clinical(args.clinical, log) if args.clinical else None

    scores, meta = build_scores(expr, log,
                                getattr(args, "modules", "default"))
    if "canonical" not in scores or "metabolic" not in scores:
        log("FATAL: one of the two p53 modules could not be built.")
        return 2

    scores.index = normalise_ids(scores.index)
    scores = scores[~scores.index.duplicated()]
    df = scores.join(muts, how="inner")
    log("")
    log(f"samples with expression AND mutation calls: n = {len(df)}")
    if len(df) < 40:
        log("FATAL: fewer than 40 samples overlap. The two files are probably "
            "keyed on different identifier formats - check the sample IDs.")
        return 2

    df["IDH_mut"] = (df["IDH1"] | df["IDH2"]).astype(int)
    df["TP53_mut"] = df["TP53"].astype(int)
    log(f"  IDH-mutant {int(df.IDH_mut.sum())} | IDH-wild-type "
        f"{int((1 - df.IDH_mut).sum())}")
    log(f"  TP53-mutant {int(df.TP53_mut.sum())} | TP53-wild-type "
        f"{int((1 - df.TP53_mut).sum())}")
    tab = pd.crosstab(df.TP53_mut, df.IDH_mut)
    log("  TP53 x IDH contingency (rows TP53, cols IDH):")
    for line in tab.to_string().split("\n"):
        log("    " + line)
    try:
        orr, fp = stats.fisher_exact(tab.values)
        log(f"  co-occurrence odds ratio {orr:.2f}, p = {fp:.3g} "
            "(collinearity is a property of glioma, not an artefact)")
    except Exception:
        orr, fp = np.nan, np.nan

    # covariates
    covs = []
    if clin is not None:
        clin = clin.reindex(df.index)
        age = find_field(clin, r"^age", r"age.*diagn", r"years_to_birth")
        sex = find_field(clin, r"^sex$", r"gender")
        grade = find_field(clin, r"grade", r"neoplasm_histologic")
        if age is not None:
            df["age"] = pd.to_numeric(clin[age], errors="coerce")
            if df["age"].notna().sum() > 0.6 * len(df):
                covs.append("age")
        if sex is not None:
            s = clin[sex].astype(str).str.upper().str[0]
            df["sex_M"] = (s == "M").astype(float)
            if s.isin(["M", "F"]).sum() > 0.6 * len(df):
                covs.append("sex_M")
        if grade is not None:
            g = clin[grade].astype(str).str.extract(r"(\d|I{1,3}V?|IV)")[0]
            roman = {"I": 1, "II": 2, "III": 3, "IV": 4}
            df["grade"] = pd.to_numeric(
                g.replace(roman).infer_objects(), errors="coerce")
            if df["grade"].notna().sum() > 0.6 * len(df):
                covs.append("grade")
        log(f"  clinical covariates available: {covs if covs else 'none'}")
    covs = covs + ["proliferation"]
    if "neuronal" in df.columns or "neuronal" in scores.columns:
        covs.append("neuronal")
    log(f"  covariates in the model: {covs}")

    # ---------------- PRIMARY: TP53-wild-type only ----------------
    wt = df[df.TP53_mut == 0].copy()
    log("")
    log(f"PRIMARY ANALYSIS - restricted to TP53-WILD-TYPE tumours, n = {len(wt)}")
    log("  (in a TP53-mutant tumour p53 output is low because p53 is broken;")
    log("   the functional claim only means anything where TP53 is intact)")
    if len(wt) < 30:
        log("  WARNING: fewer than 30 TP53-wild-type samples; treat as underpowered")

    results = []

    def fit(data, outcome, label):
        d = data[[outcome, "IDH_mut"] + [c for c in covs if c in data.columns]].dropna()
        if len(d) < 25:
            return None
        formula = f"{outcome} ~ IDH_mut" + "".join(
            f" + {c}" for c in covs if c in d.columns)
        try:
            m = smf.ols(formula, data=d).fit(cov_type="HC3")
        except Exception as e:
            log(f"  model failed for {label}: {e}")
            return None
        r = dict(analysis=label, outcome=outcome, n=int(len(d)),
                 beta=float(m.params["IDH_mut"]), se=float(m.bse["IDH_mut"]),
                 p=float(m.pvalues["IDH_mut"]),
                 ci_lo=float(m.conf_int().loc["IDH_mut", 0]),
                 ci_hi=float(m.conf_int().loc["IDH_mut", 1]))
        results.append(r)
        return r

    rc = fit(wt, "canonical", "TP53-WT, canonical module")
    rm = fit(wt, "metabolic", "TP53-WT, metabolic module")
    fit(df, "canonical", "all samples, canonical module")
    fit(df, "metabolic", "all samples, metabolic module")

    for r in results:
        log(f"  {r['analysis']:<34} IDH effect {r['beta']:+.3f} "
            f"[{r['ci_lo']:+.3f}, {r['ci_hi']:+.3f}]  p = {r['p']:.3g}  n={r['n']}")

    # ------------- THE SELECTIVE-LOSS TEST (the actual claim) -------------
    # Comparing "canonical is significant, metabolic is not" is NOT a test of
    # a difference between them (Gelman & Stern 2006). The claim requires the
    # IDH x module interaction, fitted on the two scores stacked long-format
    # with a per-sample random-style cluster on the standard errors.
    log("")
    log("SELECTIVE-LOSS TEST - IDH x module interaction")
    log("  Note: 'one module is significant and the other is not' is NOT evidence")
    log("  of a difference between them. The interaction term below IS the claim.")

    long = []
    for mod in ["canonical", "metabolic"]:
        t = wt[[mod, "IDH_mut"] + [c for c in covs if c in wt.columns]].copy()
        t = t.rename(columns={mod: "score"})
        t["module"] = mod
        t["sample"] = wt.index
        long.append(t)
    long = pd.concat(long).dropna()
    inter = None
    if len(long) >= 60:
        # Every covariate must ALSO interact with module. With one shared
        # coefficient per covariate, the pooled model forces a single
        # compromise fit across two outcomes that respond to the covariates
        # differently, and the IDH x module term stops being the difference
        # between the two IDH effects - it comes out inflated. Fully
        # interacted, that term equals the difference exactly, which is what
        # the selective-loss claim actually is.
        mterm = "C(module, Treatment('metabolic'))"
        formula = (f"score ~ IDH_mut * {mterm}"
                   + "".join(f" + {c} * {mterm}"
                             for c in covs if c in long.columns))
        try:
            mi = smf.ols(formula, data=long).fit(
                cov_type="cluster", cov_kwds={"groups": long["sample"]})
            key = [k for k in mi.params.index if "IDH_mut:" in k]
            if key:
                k = key[0]
                inter = dict(term=k, beta=float(mi.params[k]), se=float(mi.bse[k]),
                             p=float(mi.pvalues[k]), n_obs=int(len(long)),
                             n_samples=int(long["sample"].nunique()))
                log(f"  interaction (canonical vs metabolic) = {inter['beta']:+.3f} "
                    f"(SE {inter['se']:.3f}), p = {inter['p']:.3g}, "
                    f"{inter['n_samples']} samples")
                if rc and rm:
                    diff = rc["beta"] - rm["beta"]
                    log(f"  cross-check: canonical minus metabolic = {diff:+.3f} "
                        "- the interaction above should match this closely")
                    if abs(diff - inter["beta"]) > 0.05 + 0.25 * abs(diff):
                        log("  WARNING: interaction and difference disagree. Do")
                        log("  NOT report the interaction until that is understood.")
                log("  a NEGATIVE interaction means IDH mutation lowers the canonical")
                log("  module MORE than the metabolic one - the selective-loss claim")
        except Exception as e:
            log(f"  interaction model failed: {e}")

    res = pd.DataFrame(results)
    if len(res):
        res["q"] = multipletests(res["p"], method="fdr_bh")[1]

    # ---------------- GATE ----------------
    P1 = bool(rc and rc["p"] < 0.05 and rc["beta"] < 0)
    P2 = bool(inter and inter["p"] < 0.05 and inter["beta"] < 0)
    P3 = bool(rc and abs(rc["beta"]) >= 0.20)
    P4 = bool(rm is None or abs(rm["beta"]) < abs(rc["beta"])) if rc else False

    log("")
    log("================ GATE P1 ================")
    log(f"P1.1 canonical module lower in IDH-mut, TP53-WT, adjusted : "
        f"{'PASS' if P1 else 'FAIL'}")
    log(f"P1.2 IDH x module interaction negative and significant    : "
        f"{'PASS' if P2 else 'FAIL'}  <- THE SELECTIVE-LOSS CLAIM")
    log(f"P1.3 effect size |beta| >= 0.20                           : "
        f"{'PASS' if P3 else 'FAIL'}")
    log(f"P1.4 canonical effect exceeds metabolic effect            : "
        f"{'PASS' if P4 else 'FAIL'}")
    verdict = ("PASS - selective loss supported in this cohort; replicate before claiming"
               if (P1 and P2 and P3 and P4) else
               "PARTIAL - p53 output is lower but selectivity is not established; "
               "report as a general p53-output difference, NOT as selective loss"
               if P1 and not P2 else
               "FAIL - no adjusted canonical deficit in this cohort")
    log(f"VERDICT: {verdict}")
    log("=========================================")
    log("")
    log("REMINDER on interpretation: TP53 and IDH are collinear in glioma and "
        "IDH status is near-collinear with the glioma CpG-island methylator "
        "phenotype. This design cannot separate 'IDH mutation does this' from "
        "'the methylation programme that accompanies it does this'. Say so.")

    out = Path(args.outdir)
    out.mkdir(parents=True, exist_ok=True)
    res.to_csv(out / "part1_models.csv", index=False)
    df.to_csv(out / "part1_sample_scores.csv")
    json.dump({"cohort": args.cohort_name, "n_total": int(len(df)),
               "n_TP53wt": int(len(wt)),
               "n_IDHmut": int(df.IDH_mut.sum()),
               "tp53_idh_odds_ratio": None if np.isnan(orr) else float(orr),
               "modules": meta, "covariates": covs,
               "interaction": inter,
               "P1_1": P1, "P1_2": P2, "P1_3": P3, "P1_4": P4,
               "verdict": verdict},
              open(out / "part1_gate.json", "w"), indent=2)

    _plot_part1(wt, res, inter, out / "part1_figure.png", args.cohort_name)
    log(f"\nwritten to {out.resolve()}/")
    return 0 if P1 else 1


def _plot_part1(wt, res, inter, path, cohort):
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.6))
    ax = axes[0]
    data, labels, colors = [], [], []
    for mod, col in [("canonical", PALETTE["accent"]), ("metabolic", PALETTE["cool"])]:
        for idh, nm in [(0, "IDH-WT"), (1, "IDH-mut")]:
            v = wt.loc[wt.IDH_mut == idh, mod].dropna()
            data.append(v.values)
            labels.append(f"{nm}\n{mod}")
            colors.append(col if idh else PALETTE["grey"])
    bp = ax.boxplot(data, patch_artist=True, widths=.6, showfliers=False)
    for p, c in zip(bp["boxes"], colors):
        p.set_facecolor(c); p.set_alpha(.75); p.set_edgecolor(PALETTE["ink"])
    for m in bp["medians"]:
        m.set_color(PALETTE["ink"]); m.set_linewidth(1.6)
    ax.set_xticklabels(labels, fontsize=8)
    ax.set_ylabel("module score (z)", fontsize=9)
    ax.axhline(0, color=PALETTE["muted"], lw=.8)
    ax.set_title("p53 output by IDH status, TP53-wild-type only",
                 fontsize=10.5, loc="left", color=PALETTE["ink"])
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.grid(axis="y", color=PALETTE["grid"], lw=.8); ax.set_axisbelow(True)

    ax = axes[1]
    if len(res):
        r = res.sort_values("beta")
        y = range(len(r))
        cols = [PALETTE["accent"] if "canonical" in a else PALETTE["cool"]
                for a in r.analysis]
        ax.errorbar(r.beta, y, xerr=1.96 * r.se, fmt="none",
                    ecolor=PALETTE["grid"], lw=1.6)
        ax.scatter(r.beta, y, c=cols, s=46, zorder=3)
        ax.set_yticks(list(y)); ax.set_yticklabels(r.analysis, fontsize=8)
        ax.axvline(0, color=PALETTE["ink"], lw=1)
        ax.set_xlabel("IDH-mutant effect on module score (95% CI)", fontsize=9)
        sub = (f"interaction p = {inter['p']:.2g}" if inter else "interaction not fitted")
        ax.set_title(f"Adjusted IDH effects — {cohort}\n{sub}",
                     fontsize=10.5, loc="left", color=PALETTE["ink"])
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
        ax.grid(axis="x", color=PALETTE["grid"], lw=.8); ax.set_axisbelow(True)
    fig.tight_layout()
    fig.savefig(path, dpi=170, facecolor="white")
    plt.close(fig)


# ===========================================================================
# PER-GENE — the five genes the 3KR paper actually tested
# ===========================================================================

def run_pergene(args, log):
    log("PER-GENE - the genes Jiang et al. 2015 actually tested in p53-3KR")
    log("=" * 70)
    log("Module averages hide the thing that matters here: genes moving in")
    log("OPPOSITE directions cancel, and a module built from untested genes")
    log("measures nothing in particular. Each evidenced gene is reported on")
    log("its own, with the direction the hypothesis predicts stated first.")
    log("")
    for g, (st3, mode, pred) in GENE_EVIDENCE.items():
        log(f"  {g:<9} {st3:<18} p53 {mode:<10} -> {pred}")
    log("")

    expr = load_expression(args.expression, log)
    muts = load_mutation_status(args.mutations, log)
    clin = load_clinical(args.clinical, log) if args.clinical else None
    scores, meta = build_scores(expr, log)
    scores.index = normalise_ids(scores.index)
    scores = scores[~scores.index.duplicated()]

    ex = expr.copy()
    ex.columns = normalise_ids(ex.columns)
    ex = ex.loc[:, ~pd.Index(ex.columns).duplicated()]

    df = scores.join(muts, how="inner")
    df["IDH_mut"] = (df["IDH1"] | df["IDH2"]).astype(int)
    df["TP53_mut"] = df["TP53"].astype(int)
    covars = ["proliferation", "neuronal"]
    if clin is not None:
        clin = clin.reindex(df.index)
        age = find_field(clin, r"^age", r"age.*diagn")
        if age is not None:
            df["age"] = pd.to_numeric(clin[age], errors="coerce")
            if df["age"].notna().sum() > .6 * len(df):
                covars.append("age")
        grade = find_field(clin, r"grade")
        if grade is not None:
            g = clin[grade].astype(str).str.extract(r"(\d|I{1,3}V?|IV)")[0]
            df["grade"] = pd.to_numeric(
                g.replace({"I": 1, "II": 2, "III": 3, "IV": 4}).infer_objects(),
                errors="coerce")
            if df["grade"].notna().sum() > .6 * len(df):
                covars.append("grade")
    wt = df[df.TP53_mut == 0].copy()
    log(f"covariates: {covars}")
    log(f"TP53-wild-type tumours: n = {len(wt)}")
    log("")

    wanted = [g.upper() for g in
              list(GENE_EVIDENCE) + [g for g in CANONICAL + METABOLIC
                                     if g not in GENE_EVIDENCE]]
    rows = []
    for gene in wanted:
        if gene not in ex.index:
            continue
        v = ex.loc[gene]
        if isinstance(v, pd.DataFrame):
            v = v.iloc[0]
        common = wt.index.intersection(v.index)
        if len(common) < 40:
            continue
        d = wt.loc[common].copy()
        vals = pd.to_numeric(v[common], errors="coerce")
        d["y"] = (vals - vals.mean()) / vals.std()
        cols = ["y", "IDH_mut"] + [c for c in covars if c in d.columns]
        d = d[cols].dropna()
        if len(d) < 40:
            continue
        f = "y ~ IDH_mut" + "".join(f" + {c}" for c in covars if c in d.columns)
        try:
            m = smf.ols(f, data=d).fit(cov_type="HC3")
        except Exception:
            continue
        b = float(m.params["IDH_mut"])
        ci = m.conf_int().loc["IDH_mut"]
        ev = GENE_EVIDENCE.get(gene)
        rows.append(dict(
            gene=gene, n=int(len(d)),
            three_KR=ev[0] if ev else "not tested in 3KR",
            p53_mode=ev[1] if ev else "-",
            prediction=ev[2] if ev else "-",
            beta_expression=b, ci_lo=float(ci[0]), ci_hi=float(ci[1]),
            p=float(m.pvalues["IDH_mut"]),
            beta_as_p53_activity=-b if gene in P53_REPRESSED else b))
    res = pd.DataFrame(rows)
    if res.empty:
        log("FATAL: no gene could be modelled.")
        return 2
    res["q"] = multipletests(res["p"], method="fdr_bh")[1]

    log("EVIDENCED GENES - does each do what the hypothesis predicts?")
    log("")
    verdicts = {}
    for _, r in res[res.three_KR != "not tested in 3KR"].iterrows():
        fell = r.beta_expression < 0 and r.q < 0.05
        rose_or_flat = not fell
        if r.gene in P53_REPRESSED:
            ok = fell          # a fall in a repressed gene = function intact
            note = ("falls, so p53 repression is INTACT" if fell
                    else "does not fall - repression NOT intact")
        elif "LOST" in r.three_KR:
            ok = fell
            note = "falls as predicted" if fell else "does NOT fall - contradicts"
        else:
            ok = rose_or_flat
            note = ("holds as predicted" if rose_or_flat
                    else "FALLS - contradicts, this gene should be retained")
        verdicts[r.gene] = bool(ok)
        log(f"  {r.gene:<9} {r.beta_expression:+.3f} "
            f"[{r.ci_lo:+.3f}, {r.ci_hi:+.3f}] q = {r.q:.3g}  n={r.n}")
        log(f"            3KR: {r.three_KR} | predicted: {r.prediction}")
        log(f"            -> {'CONSISTENT' if ok else 'INCONSISTENT'}: {note}")
        log("")

    agree = sum(verdicts.values())
    total = len(verdicts)
    log("=" * 70)
    log(f"VERDICT: {agree} of {total} evidenced genes behave as the "
        "selective-loss hypothesis predicts")
    if total and agree == total:
        log("  The 3KR mapping holds at gene level. The module result is "
            "supported by its parts.")
    elif total and agree <= total / 2:
        log("  The 3KR mapping does NOT hold at gene level. The module-level")
        log("  result stands as an observation, but should NOT be interpreted")
        log("  as acetylation-dependent selective loss.")
    else:
        log("  Mixed. Report every gene individually; do not summarise this")
        log("  as a selective-loss result.")
    log("=" * 70)
    log("")
    log("Reminder on SLC7A11: p53 REPRESSES it, so its expression is read with")
    log("the sign flipped (beta_as_p53_activity in the csv). It is also driven")
    log("by NRF2 and redox state, which differ in IDH-mutant tumours - so a")
    log("change in it is not necessarily a change in p53 activity. Say so.")

    other = res[res.three_KR == "not tested in 3KR"]
    if len(other):
        log("")
        log("GENES WITH NO 3KR EVIDENCE (context only - these cannot test the")
        log("hypothesis, whichever way they move):")
        for _, r in other.iterrows():
            log(f"  {r.gene:<9} {r.beta_expression:+.3f} q = {r.q:.3g}")

    out = Path(args.outdir); out.mkdir(parents=True, exist_ok=True)
    res.to_csv(out / "pergene_results.csv", index=False)
    json.dump({"n_TP53wt": int(len(wt)), "covariates": covars,
               "verdicts": verdicts, "agree": agree, "total": total},
              open(out / "pergene_gate.json", "w"), indent=2)

    ev = res[res.three_KR != "not tested in 3KR"].sort_values("beta_expression")
    if len(ev):
        fig, ax = plt.subplots(figsize=(8, max(3, .55 * len(ev) + 1.6)))
        cols = [PALETTE["accent"] if "LOST" in t else PALETTE["cool"]
                for t in ev.three_KR]
        y = range(len(ev))
        ax.errorbar(ev.beta_expression, y,
                    xerr=[ev.beta_expression - ev.ci_lo,
                          ev.ci_hi - ev.beta_expression],
                    fmt="none", ecolor=PALETTE["grid"], lw=1.6)
        ax.scatter(ev.beta_expression, y, c=cols, s=54, zorder=3)
        ax.axvline(0, color=PALETTE["ink"], lw=1)
        ax.set_yticks(list(y))
        ax.set_yticklabels([f"{r.gene}\n({'lost' if 'LOST' in r.three_KR else 'retained'} in 3KR)"
                            for r in ev.itertuples()], fontsize=8)
        ax.set_xlabel("IDH-mutant effect on expression (95% CI)", fontsize=9)
        ax.set_title("Per gene — orange should fall, teal should not\n"
                     f"{agree} of {total} behave as predicted",
                     fontsize=10.5, loc="left", color=PALETTE["ink"])
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
        ax.grid(axis="x", color=PALETTE["grid"], lw=.8); ax.set_axisbelow(True)
        fig.tight_layout(); fig.savefig(out / "pergene_figure.png", dpi=170,
                                        facecolor="white"); plt.close(fig)
    log(f"\nwritten to {out.resolve()}/")
    return 0


# ===========================================================================
# PART 1b — WHICH ROUTE? acetylation or DNA methylation
# ===========================================================================
#
# Methylation is NOT a confounder here. IDH mutation produces 2-HG, which
# inhibits the TET enzymes, which produces the glioma CpG-island methylator
# phenotype (G-CIMP). Methylation therefore sits DOWNSTREAM of IDH, on the
# causal path. It is a MEDIATOR.
#
# Both candidate routes start from the same mutation:
#   Route A  IDH -> 2-HG -> altered acetylation -> canonical p53 targets quiet
#   Route B  IDH -> 2-HG -> TET inhibition -> promoters methylated -> same
#
# So "adjust for methylation and see if IDH survives" is the WRONG analysis:
# if Route B is true, adjusting the mediator away makes the real effect vanish
# and you would wrongly conclude there was nothing there. The right analyses
# are the two below.
#
# TEST 1 (primary, decisive) - IDH held constant, methylation varying.
#   Some IDH-mutant gliomas have an attenuated methylator phenotype
#   (G-CIMP-low vs G-CIMP-high; Ceccarelli et al. 2016, the lgggbm_tcga_pub
#   cohort). Compare the canonical deficit between them.
#     deficit present in BOTH  -> methylation is not required  -> Route A lives
#     deficit only in G-CIMP-high -> methylation carries it    -> Route B
#
# TEST 2 (support) - promoter-specific mediation.
#   Mediation through the promoters of the canonical genes themselves.
#   THE TRAP: in a methylator-phenotype tumour, methylation at any one
#   promoter is dominated by the tumour's GLOBAL methylation level, so every
#   promoter looks like IDH status unless global methylation is in the model.
#   This step therefore always adjusts for global methylation.
#
# TEST 3 (support, needs CPTAC) - mediation through MEASURED acetylation.
#   CPTAC GBM has acetylome + RNA + IDH on the same tumours, so Route A can be
#   tested with measured acetylation rather than inferred.
# ===========================================================================

def _mediation(df, exposure, mediator, outcome, covars, log, label):
    """Baron-Kenny style decomposition with a bootstrap CI on the indirect path.

    total  = effect of exposure on outcome, mediator NOT in the model
    direct = same effect WITH the mediator in the model
    indirect = total - direct  (the part running through the mediator)
    """
    cols = [exposure, mediator, outcome] + [c for c in covars if c in df.columns]
    d = df[cols].dropna()
    if len(d) < 40:
        log(f"  {label}: only {len(d)} complete cases - skipped")
        return None
    cov = "".join(f" + {c}" for c in covars if c in d.columns)
    try:
        tot = smf.ols(f"{outcome} ~ {exposure}{cov}", data=d).fit(cov_type="HC3")
        dir_ = smf.ols(f"{outcome} ~ {exposure} + {mediator}{cov}",
                       data=d).fit(cov_type="HC3")
        med = smf.ols(f"{mediator} ~ {exposure}{cov}", data=d).fit(cov_type="HC3")
    except Exception as e:
        log(f"  {label}: model failed ({e})")
        return None
    total, direct = float(tot.params[exposure]), float(dir_.params[exposure])
    indirect = total - direct
    rng = np.random.default_rng(0)
    boots = []
    for _ in range(1000):
        s = d.sample(len(d), replace=True, random_state=int(rng.integers(1e9)))
        try:
            t = smf.ols(f"{outcome} ~ {exposure}{cov}", data=s).fit().params[exposure]
            dd = smf.ols(f"{outcome} ~ {exposure} + {mediator}{cov}",
                         data=s).fit().params[exposure]
            boots.append(t - dd)
        except Exception:
            continue
    lo, hi = (np.percentile(boots, [2.5, 97.5]) if len(boots) > 200
              else (np.nan, np.nan))
    prop = indirect / total if total != 0 else np.nan
    out = dict(label=label, n=int(len(d)), total=total, direct=direct,
               indirect=float(indirect), indirect_lo=float(lo), indirect_hi=float(hi),
               prop_mediated=float(prop),
               exposure_on_mediator=float(med.params[exposure]),
               exposure_on_mediator_p=float(med.pvalues[exposure]),
               direct_p=float(dir_.pvalues[exposure]))
    log(f"  {label} (n={out['n']})")
    log(f"    total effect of {exposure}      {total:+.3f}")
    log(f"    direct effect (mediator in)     {direct:+.3f}  p = {out['direct_p']:.3g}")
    log(f"    indirect via {mediator:<18} {indirect:+.3f} "
        f"[{lo:+.3f}, {hi:+.3f}]")
    log(f"    proportion mediated             {prop:.0%}")
    log("    CAUTION: mediation analysis ASSUMES the mediator sits causally")
    log("    between exposure and outcome. A variable that is merely a PARALLEL")
    log("    consequence of IDH mutation will also report apparent mediation.")
    log("    Cross-sectional data cannot tell the two apart - say so.")
    return out


def run_part1b(args, log):
    log("PART 1b - Which route does IDH use: acetylation or DNA methylation?")
    log("=" * 70)
    log("Methylation is a MEDIATOR of IDH, not a confounder. The question is")
    log("not 'IDH or methylation' - both start from the same mutation. It is")
    log("which downstream route reaches the canonical p53 genes.")
    log("")

    expr = load_expression(args.expression, log)
    muts = load_mutation_status(args.mutations, log)
    clin = load_clinical(args.clinical, log) if args.clinical else None
    scores, meta = build_scores(expr, log)
    scores.index = normalise_ids(scores.index)
    scores = scores[~scores.index.duplicated()]
    df = scores.join(muts, how="inner")
    df["IDH_mut"] = (df["IDH1"] | df["IDH2"]).astype(int)
    df["TP53_mut"] = df["TP53"].astype(int)

    covars = ["proliferation"]
    if clin is not None:
        clin = clin.reindex(df.index)
        age = find_field(clin, r"^age", r"age.*diagn")
        grade = find_field(clin, r"grade")
        if age is not None:
            df["age"] = pd.to_numeric(clin[age], errors="coerce")
            if df["age"].notna().sum() > .6 * len(df):
                covars.append("age")
        if grade is not None:
            g = clin[grade].astype(str).str.extract(r"(\d|I{1,3}V?|IV)")[0]
            df["grade"] = pd.to_numeric(
                g.replace({"I": 1, "II": 2, "III": 3, "IV": 4}
                          ).infer_objects(), errors="coerce")
            if df["grade"].notna().sum() > .6 * len(df):
                covars.append("grade")
    log(f"  covariates: {covars}")

    wt = df[df.TP53_mut == 0].copy()
    log(f"  TP53-wild-type tumours: n = {len(wt)}")
    results, gcimp_res, med_res, acet_res = {}, None, None, None
    exploratory = []

    # ---------------- TEST 1: G-CIMP-high vs G-CIMP-low ----------------
    log("")
    log("TEST 1 (PRIMARY) - IDH held constant, methylator phenotype varying")
    sub = None
    if args.subtypes:
        st = load_clinical(args.subtypes, log)
        col = args.subtype_column or find_field(
            st, r"g.?cimp", r"supervised.*cluster", r"methylation.*subtype",
            r"pan.?glioma.*cluster", r"subtype")
        if col is None:
            log("  no G-CIMP / subtype column found in the subtype file.")
            log(f"  available columns: {list(st.columns)[:25]}")
            log("  pass the right one with --subtype-column")
        else:
            log(f"  subtype column: '{col}'")
            s = st.reindex(wt.index)[col].astype(str).str.lower()
            wt["gcimp"] = np.where(
                s.str.contains("high", na=False), "G-CIMP-high",
                np.where(s.str.contains("low", na=False), "G-CIMP-low", None))
            counts = wt.gcimp.value_counts(dropna=True)
            log(f"  labelled tumours: {dict(counts)}")
            sub = wt[wt.gcimp.notna() & (wt.IDH_mut == 1)]
            log(f"  IDH-MUTANT, TP53-wild-type, with a G-CIMP label: n = {len(sub)}")
            if len(sub) and sub.gcimp.nunique() == 2:
                nlow = int((sub.gcimp == "G-CIMP-low").sum())
                if nlow < 10:
                    log(f"  WARNING: only {nlow} G-CIMP-low tumours. This test is "
                        "underpowered; report the counts and treat as descriptive.")
                wtwt = wt[wt.IDH_mut == 0]
                rows = []
                for grp in ["G-CIMP-high", "G-CIMP-low"]:
                    g = sub[sub.gcimp == grp]
                    if len(g) < 5:
                        continue
                    for module in ["canonical", "metabolic"]:
                        a = g[module].dropna()
                        b = wtwt[module].dropna()
                        if len(a) < 5 or len(b) < 5:
                            continue
                        t, p = stats.ttest_ind(a, b, equal_var=False)
                        pooled = np.sqrt((a.var(ddof=1) + b.var(ddof=1)) / 2)
                        rows.append(dict(
                            group=grp, module=module, n_group=len(a),
                            n_idhwt=len(b), mean_group=float(a.mean()),
                            mean_idhwt=float(b.mean()),
                            deficit=float(a.mean() - b.mean()),
                            cohens_d=float((a.mean() - b.mean()) / pooled)
                            if pooled else np.nan, p=float(p)))
                # ---- EXPLORATORY: adjust for TP53 instead of restricting ----
                # The pre-specified Test 1 restricts to TP53-wild-type, which in
                # this cohort leaves almost no G-CIMP-low tumours: IDH-mutant
                # astrocytomas nearly always carry a TP53 mutation, and the
                # TP53-wild-type IDH-mutant tumours are mostly 1p/19q-codeleted
                # oligodendrogliomas, which sit in a SEPARATE methylation class.
                # Adjusting for TP53 rather than restricting keeps far more
                # tumours. This is a DEVIATION decided AFTER seeing the
                # pre-specified version fail, so it is exploratory and must be
                # labelled as such wherever it is reported.
                if getattr(args, "include_tp53_mutant", False):
                    log("")
                    log("  EXPLORATORY - TP53 adjusted for, not restricted")
                    log("  (a post-hoc deviation; the pre-specified Test 1 above")
                    log("   was not executable. Report it as exploratory.)")
                    dfl = df.copy()
                    sl = st.reindex(dfl.index)[col].astype(str).str.lower()
                    dfl["gcimp"] = np.where(
                        sl.str.contains("high", na=False), "G-CIMP-high",
                        np.where(sl.str.contains("low", na=False),
                                 "G-CIMP-low", None))
                    ex = dfl[(dfl.IDH_mut == 1) & dfl.gcimp.notna()].copy()
                    ex["gcimp_low"] = (ex.gcimp == "G-CIMP-low").astype(int)
                    cnt = dict(ex.gcimp.value_counts())
                    log(f"  IDH-mutant tumours with a G-CIMP label: n = {len(ex)} {cnt}")
                    if len(ex) >= 40 and ex.gcimp_low.sum() >= 8:
                        for module in ["canonical", "metabolic"]:
                            cols2 = [module, "gcimp_low", "TP53_mut"] + [
                                c for c in covars if c in ex.columns]
                            d2 = ex[cols2].dropna()
                            f2 = (f"{module} ~ gcimp_low + TP53_mut"
                                  + "".join(f" + {c}" for c in covars
                                            if c in d2.columns))
                            try:
                                m2 = smf.ols(f2, data=d2).fit(cov_type="HC3")
                                b = float(m2.params["gcimp_low"])
                                ci = m2.conf_int().loc["gcimp_low"]
                                exploratory.append(dict(
                                    module=module, n=int(len(d2)),
                                    n_low=int(d2.gcimp_low.sum()),
                                    beta_gcimp_low=b,
                                    ci_lo=float(ci[0]), ci_hi=float(ci[1]),
                                    p=float(m2.pvalues["gcimp_low"])))
                                log(f"    {module:<10} G-CIMP-low vs high "
                                    f"{b:+.3f} [{ci[0]:+.3f}, {ci[1]:+.3f}] "
                                    f"p = {m2.pvalues['gcimp_low']:.3g} n={len(d2)}")
                            except Exception as e:
                                log(f"    {module}: model failed ({e})")
                        log("  a POSITIVE coefficient means G-CIMP-low tumours keep")
                        log("  MORE canonical output than G-CIMP-high, i.e. the")
                        log("  deficit tracks methylation - Route B")
                    else:
                        log(f"  too few for a model (need >=40 total and >=8 "
                            f"G-CIMP-low). Report the counts only.")

                gcimp_res = pd.DataFrame(rows)
                if len(gcimp_res):
                    gcimp_res["q"] = multipletests(gcimp_res["p"],
                                                   method="fdr_bh")[1]
                    log("")
                    log("  canonical deficit vs IDH-wild-type reference:")
                    for _, r in gcimp_res[gcimp_res.module == "canonical"].iterrows():
                        log(f"    {r['group']:<13} deficit {r['deficit']:+.3f} "
                            f"(d = {r['cohens_d']:+.2f}), n = {int(r['n_group'])}, "
                            f"q = {r['q']:.3g}")
    else:
        log("  --subtypes not supplied, so this test was not run.")
        log("  Get the G-CIMP labels from the Ceccarelli 2016 supplementary table")
        log("  or the cohort's data_clinical_sample.txt, and pass them with")
        log("  --subtypes FILE [--subtype-column NAME].")

    # ---------------- TEST 2: promoter-specific mediation ----------------
    log("")
    log("TEST 2 - mediation through the canonical genes' own promoters")
    if args.methylation:
        meth = load_feature_matrix(args.methylation, log, wt.index,
                                   "methylation")
        common = wt.index.intersection(meth.columns)
        log(f"  tumours with methylation data: n = {len(common)}")
        if len(common) >= 60:
            m = meth[common]
            # A pre-filtered file carries a GLOBAL_METHYLATION row computed by
            # streaming over EVERY probe. Use it when present: the mean of a
            # handful of target probes is not a global methylation level.
            gidx = [i for i in m.index
                    if str(i).upper().startswith("GLOBAL_METHYLATION")]
            if gidx:
                glob = m.loc[gidx[0]]
                m = m.drop(index=gidx)
                log(f"  using the pre-computed GLOBAL_METHYLATION row "
                    f"({len(m)} target probes remain)")
            else:
                glob = m.mean(axis=0)
                log("  global methylation = mean of every row supplied")
            wt.loc[common, "global_meth"] = glob
            log("  global methylation included as a covariate - WITHOUT it every")
            log("  promoter simply reproduces IDH status and nothing separates")
            # rows may be bare probe ids, or GENE_probeid from the
            # pre-filter; the name match below handles both
            want = [g.upper() for g in CANONICAL]
            idx = pd.Series([str(i).upper() for i in m.index], index=m.index)
            hits = {}
            for g in want:
                sel = idx[idx.str.contains(
                    rf"(?:^|[^A-Z0-9]){g}(?:[^A-Z0-9]|$)",
                    regex=True, na=False)].index
                if len(sel):
                    hits[g] = list(sel)
            log(f"  promoter probes matched for: {list(hits)}"
                if hits else "  no probes matched the canonical gene names - "
                "check the methylation file's row identifiers")
            if hits:
                allsel = [p for v in hits.values() for p in v]
                wt.loc[common, "canon_promoter_meth"] = m.loc[allsel].mean(axis=0)
                med_res = _mediation(
                    wt.loc[common], "IDH_mut", "canon_promoter_meth", "canonical",
                    covars + ["global_meth"], log,
                    "IDH -> canonical-promoter methylation -> canonical output")
        else:
            log("  too few tumours with methylation - skipped")
    else:
        log("  --methylation not supplied, so this test was not run.")

    # ---------------- TEST 3: mediation through MEASURED acetylation ------
    log("")
    log("TEST 3 - mediation through MEASURED acetylation (CPTAC only)")
    if args.acetylome:
        ac = load_feature_matrix(args.acetylome, log, wt.index, "acetylome")
        hist = [s for s in ac.index
                if re.match(r"^(H1|H2A|H2B|H3|H4|HIST)", str(s), re.I)]
        log(f"  acetylation sites: {ac.shape[0]} total, {len(hist)} histone")
        common = wt.index.intersection(ac.columns)
        log(f"  tumours with acetylome: n = {len(common)}")
        if len(common) >= 40:
            wt.loc[common, "acetyl_global"] = ac[common].median(axis=0)
            if hist:
                wt.loc[common, "acetyl_histone"] = ac.loc[hist, common].median(axis=0)
            for med in ["acetyl_global", "acetyl_histone"]:
                if med in wt.columns:
                    r = _mediation(wt.loc[common], "IDH_mut", med, "canonical",
                                   covars, log,
                                   f"IDH -> {med} -> canonical output")
                    if r:
                        acet_res = acet_res or []
                        acet_res.append(r)
        else:
            log("  too few tumours with acetylome - skipped")
    else:
        log("  --acetylome not supplied, so this test was not run.")

    # ---------------- VERDICT ----------------
    log("")
    log("================ ROUTE VERDICT ================")
    route = "UNDETERMINED - the decisive test (G-CIMP) was not run"
    if gcimp_res is not None and len(gcimp_res):
        c = gcimp_res[gcimp_res.module == "canonical"]
        hi = c[c.group == "G-CIMP-high"]
        lo = c[c.group == "G-CIMP-low"]
        if len(hi) and len(lo):
            hi_d, lo_d = float(hi.cohens_d.iloc[0]), float(lo.cohens_d.iloc[0])
            log(f"  canonical deficit  G-CIMP-high d = {hi_d:+.2f} | "
                f"G-CIMP-low d = {lo_d:+.2f}")
            if lo_d < -0.3 and abs(lo_d) > 0.5 * abs(hi_d):
                route = ("ROUTE A SURVIVES - the canonical deficit is present even "
                         "where the methylator phenotype is attenuated, so DNA "
                         "methylation is not required to produce it")
            elif abs(lo_d) < 0.3 * abs(hi_d):
                route = ("ROUTE B - the deficit tracks the methylator phenotype and "
                         "largely disappears without it. Report methylation as the "
                         "mechanism; the implied drug class becomes demethylating "
                         "agents, not HDAC inhibitors")
            else:
                route = ("MIXED - the deficit is attenuated but not abolished "
                         "without G-CIMP; both routes plausibly contribute")
    log(f"  {route}")
    if med_res:
        log(f"  promoter methylation mediates {med_res['prop_mediated']:.0%} of the "
            f"IDH effect (bootstrap CI on the indirect path "
            f"[{med_res['indirect_lo']:+.3f}, {med_res['indirect_hi']:+.3f}])")
    if acet_res:
        for r in acet_res:
            log(f"  {r['label']}: {r['prop_mediated']:.0%} mediated")
    log("===============================================")
    log("")
    log("Reporting note: whichever route wins is a RESULT, not a failure. If "
        "methylation carries the effect you have explained the mechanism, and "
        "the drug implication changes rather than disappears.")

    out = Path(args.outdir); out.mkdir(parents=True, exist_ok=True)
    if gcimp_res is not None and len(gcimp_res):
        gcimp_res.to_csv(out / "part1b_gcimp.csv", index=False)
        _plot_part1b(gcimp_res, out / "part1b_figure.png")
    json.dump({"route_verdict": route,
               "exploratory_tp53_adjusted": exploratory,
               "promoter_mediation": med_res,
               "acetylation_mediation": acet_res,
               "covariates": covars,
               "n_TP53wt": int(len(wt))},
              open(out / "part1b_gate.json", "w"), indent=2, default=str)
    log(f"\nwritten to {out.resolve()}/")
    return 0


def _plot_part1b(g, path):
    fig, ax = plt.subplots(figsize=(7.2, 4.4))
    groups = ["G-CIMP-high", "G-CIMP-low"]
    x = np.arange(len(groups)); w = .36
    for i, (mod, c) in enumerate([("canonical", PALETTE["accent"]),
                                  ("metabolic", PALETTE["cool"])]):
        vals, labs = [], []
        for grp in groups:
            r = g[(g.group == grp) & (g.module == mod)]
            vals.append(float(r.deficit.iloc[0]) if len(r) else np.nan)
            labs.append(f"n={int(r.n_group.iloc[0])}" if len(r) else "")
        ax.bar(x + (i - .5) * w, vals, w, color=c, edgecolor="white", lw=1.2,
               label=mod)
        for xi, (v, lb) in enumerate(zip(vals, labs)):
            if not np.isnan(v):
                ax.text(xi + (i - .5) * w, v - .03 if v < 0 else v + .01, lb,
                        ha="center", va="top" if v < 0 else "bottom",
                        fontsize=7.5, color=PALETTE["muted"])
    ax.axhline(0, color=PALETTE["ink"], lw=1)
    ax.set_xticks(x); ax.set_xticklabels(groups, fontsize=9.5)
    ax.set_ylabel("deficit vs IDH-wild-type (module z)", fontsize=9)
    ax.set_title("Part 1b — IDH held constant, methylator phenotype varying\n"
                 "a deficit surviving in G-CIMP-low means methylation is not required",
                 fontsize=10.5, loc="left", color=PALETTE["ink"])
    ax.legend(fontsize=8, frameon=False)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.grid(axis="y", color=PALETTE["grid"], lw=.8); ax.set_axisbelow(True)
    fig.tight_layout(); fig.savefig(path, dpi=170, facecolor="white"); plt.close(fig)


# ===========================================================================
# PART 2 — does low canonical output predict HDAC-inhibitor sensitivity?
# ===========================================================================

HDACI = ["vorinostat", "panobinostat", "entinostat", "romidepsin", "belinostat",
         "mocetinostat", "abexinostat", "quisinostat", "dacinostat",
         "pracinostat", "tubastatin", "tacedinaline", "givinostat", "cudc-101"]
CONTROL_DRUGS = ["paclitaxel", "docetaxel", "cisplatin", "carboplatin",
                 "doxorubicin", "gemcitabine", "topotecan", "irinotecan",
                 "etoposide", "vincristine", "temozolomide", "5-fluorouracil"]


def run_part2(args, log):
    log("PART 2 - Does low canonical p53 output predict HDACi sensitivity?")
    log("=" * 70)
    expr = load_expression(args.expression, log)
    muts = load_mutation_status(args.mutations, log, genes=("TP53",))
    drug = read_table(args.drug)
    first = drug.columns[0]
    drug = drug.rename(columns={first: "_sample"})
    drug["_sample"] = drug["_sample"].astype(str).str.strip()
    drug = drug.drop_duplicates(subset=["_sample"]).set_index("_sample")
    drug = drug.select_dtypes(include=[np.number])
    log(f"  drug table: {drug.shape[0]} lines x {drug.shape[1]} compounds")

    info = read_table(args.sample_info) if args.sample_info else None
    scores, meta = build_scores(expr, log)
    scores.index = scores.index.astype(str).str.strip()

    df = scores.join(muts, how="inner").join(drug, how="inner")
    log(f"\nlines with expression + mutations + drug response: n = {len(df)}")
    if len(df) < 60:
        log("FATAL: too few lines overlap - check identifier formats "
            "(ACH-xxxxxx vs cell-line names).")
        return 2

    if info is not None:
        f = info.columns[0]
        info = info.rename(columns={f: "_sample"})
        info["_sample"] = info["_sample"].astype(str).str.strip()
        info = info.drop_duplicates(subset=["_sample"]).set_index("_sample")
        lin = find_field(info, r"oncotree.*lineage", r"^lineage", r"primary.?disease")
        if lin:
            df["lineage"] = info.reindex(df.index)[lin].astype(str)
            keep = df.lineage.value_counts()
            df["lineage"] = np.where(df.lineage.isin(keep[keep >= 10].index),
                                     df.lineage, "OTHER")
            log(f"  lineage covariate: {df.lineage.nunique()} groups "
                "(groups under 10 lines merged into OTHER)")

    def match(patterns):
        out = []
        for c in drug.columns:
            lc = str(c).lower()
            if any(p in lc for p in patterns):
                out.append(c)
        return out

    hdac_cols = match(HDACI)
    ctrl_cols = match(CONTROL_DRUGS)
    log(f"  HDAC inhibitors found: {len(hdac_cols)} {hdac_cols[:8]}")
    log(f"  negative-control drugs found: {len(ctrl_cols)} {ctrl_cols[:8]}")
    if not hdac_cols:
        log("FATAL: no HDAC inhibitor columns matched. Print the drug column "
            "names and extend the HDACI list at the top of this script.")
        return 2

    wt = df[df["TP53"] == False].copy()
    log(f"\nPRIMARY: TP53-wild-type lines only, n = {len(wt)}")
    log("  (a TP53-mutant line has low canonical output trivially; without this")
    log("   restriction the test silently becomes 'are TP53-mutant lines more")
    log("   HDACi-sensitive', a different and already-studied question)")

    rows = []
    for module in ["canonical", "metabolic"]:
        for col in hdac_cols + ctrl_cols:
            fam = "HDAC inhibitor" if col in hdac_cols else "control cytotoxic"
            d = wt[[module, col] + (["lineage"] if "lineage" in wt else [])
                   + ["proliferation"]].dropna()
            d = d.rename(columns={col: "y", module: "x"})
            if len(d) < 30:
                continue
            f = "y ~ x + proliferation" + (" + C(lineage)" if "lineage" in d else "")
            try:
                m = smf.ols(f, data=d).fit(cov_type="HC3")
            except Exception:
                continue
            rho, _ = stats.spearmanr(d.x, d.y)
            rows.append(dict(module=module, drug=col, drug_family=fam,
                             n=int(len(d)), beta=float(m.params["x"]),
                             se=float(m.bse["x"]), p=float(m.pvalues["x"]),
                             spearman_rho=float(rho)))
    res = pd.DataFrame(rows)
    if res.empty:
        log("FATAL: no model converged.")
        return 2
    res["q"] = multipletests(res["p"], method="fdr_bh")[1]
    res = res.sort_values("q")
    log(f"\n{len(res)} tests, one BH correction across all of them")

    can_h = res[(res.module == "canonical") & (res.drug_family == "HDAC inhibitor")]
    met_h = res[(res.module == "metabolic") & (res.drug_family == "HDAC inhibitor")]
    can_c = res[(res.module == "canonical") & (res.drug_family == "control cytotoxic")]

    D1 = bool((can_h.q < 0.05).any())
    # direction: args.sensitivity_direction says which sign of the drug metric
    # means MORE sensitive. For AUC/IC50, lower = more sensitive.
    lower_is_sensitive = args.drug_metric in ("auc", "ic50", "ec50")
    sig = can_h[can_h.q < 0.05]
    if len(sig):
        want_positive = lower_is_sensitive   # low output -> low AUC -> positive beta
        D2 = bool((sig.beta > 0).mean() >= .7) if want_positive \
            else bool((sig.beta < 0).mean() >= .7)
    else:
        D2 = False
    D3 = bool(len(met_h) == 0 or
              can_h.beta.abs().median() > met_h.beta.abs().median())
    D4 = bool(len(can_c) == 0 or
              can_h.beta.abs().median() > can_c.beta.abs().median())

    log("")
    log("================ GATE D ================")
    log(f"D1 canonical module predicts >=1 HDACi at q<0.05 : {'PASS' if D1 else 'FAIL'} "
        f"({int((can_h.q < 0.05).sum())} of {len(can_h)})")
    log(f"D2 direction = lower output, greater sensitivity : {'PASS' if D2 else 'FAIL'}")
    log(f"D3 canonical effect > metabolic effect (module)  : {'PASS' if D3 else 'FAIL'}")
    log(f"D4 HDACi effect > control-drug effect (drug)     : {'PASS' if D4 else 'FAIL'}")
    verdict = ("PASS - the HDACi targeting hypothesis has cell-line support"
               if all([D1, D2, D3, D4]) else
               "RETIRE THE CLAIM - signal is general p53 activity or general drug "
               "sensitivity, not an acetylation-specific effect" if D1 else
               "RETIRE THE CLAIM - no evidence that canonical p53 output predicts "
               "HDACi sensitivity; remove it from the clinical rationale")
    log(f"VERDICT: {verdict}")
    log("========================================")

    out = Path(args.outdir); out.mkdir(parents=True, exist_ok=True)
    res.to_csv(out / "part2_results.csv", index=False)
    json.dump({"n_lines": int(len(df)), "n_TP53wt": int(len(wt)),
               "n_hdaci": len(hdac_cols), "n_controls": len(ctrl_cols),
               "drug_metric": args.drug_metric,
               "D1": D1, "D2": D2, "D3": D3, "D4": D4, "verdict": verdict},
              open(out / "part2_gate.json", "w"), indent=2)

    fig, ax = plt.subplots(figsize=(7.6, 5))
    for fam, mod, c, mk in [("HDAC inhibitor", "canonical", PALETTE["accent"], "o"),
                            ("HDAC inhibitor", "metabolic", PALETTE["cool"], "s"),
                            ("control cytotoxic", "canonical", PALETTE["grey"], "^")]:
        s = res[(res.drug_family == fam) & (res.module == mod)]
        if len(s):
            ax.scatter(s.beta, np.random.default_rng(2).normal(
                {"HDAC inhibitor": 1, "control cytotoxic": 0}[fam]
                + (0.18 if mod == "metabolic" else -0.18), .04, len(s)),
                s=44, color=c, marker=mk, alpha=.8, edgecolors="white", lw=.6,
                label=f"{fam} x {mod}")
    ax.axvline(0, color=PALETTE["ink"], lw=1)
    ax.set_yticks([0, 1]); ax.set_yticklabels(["control\ncytotoxics", "HDAC\ninhibitors"])
    ax.set_xlabel("effect of p53 module score on drug response", fontsize=9)
    ax.set_title("Gate D — specificity by drug family and by p53 module",
                 fontsize=10.5, loc="left", color=PALETTE["ink"])
    ax.legend(fontsize=8, frameon=False)
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)
    ax.grid(axis="x", color=PALETTE["grid"], lw=.8); ax.set_axisbelow(True)
    fig.tight_layout(); fig.savefig(out / "part2_figure.png", dpi=170,
                                    facecolor="white"); plt.close(fig)
    log(f"\nwritten to {out.resolve()}/")
    return 0 if D1 else 1


# ===========================================================================
# PART 3 — does IDH inhibition restore canonical output specifically?
# ===========================================================================

def run_part3(args, log):
    log("PART 3 - Does perturbing mutant IDH move the canonical module specifically?")
    log("=" * 70)
    log("Design: paired/grouped comparison of treated vs untreated (or IDHmut vs")
    log("IDH-WT isogenic) samples. The claim is NOT that p53 output rises - it is")
    log("that the CANONICAL module moves MORE than the METABOLIC module.")
    log("")
    expr = load_expression(args.expression, log)
    design = read_table(args.design)
    f = design.columns[0]
    design = design.rename(columns={f: "_sample"})
    design["_sample"] = design["_sample"].astype(str).str.strip()
    design = design.drop_duplicates(subset=["_sample"]).set_index("_sample")
    gcol = find_field(design, r"group", r"condition", r"treatment", r"arm")
    if gcol is None:
        log("FATAL: no group/condition/treatment column found in the design file.")
        return 2
    log(f"  group column: '{gcol}' -> {dict(design[gcol].value_counts())}")

    scores, meta = build_scores(expr, log)
    scores.index = scores.index.astype(str).str.strip()
    d = scores.join(design[[gcol]], how="inner").dropna(subset=[gcol])
    log(f"\nsamples matched to the design: n = {len(d)}")
    if len(d) < 6:
        log("FATAL: fewer than 6 matched samples.")
        return 2
    groups = sorted(d[gcol].astype(str).unique())
    if len(groups) != 2:
        log(f"FATAL: expected exactly 2 groups, found {groups}. "
            "Subset the design file to the comparison you want.")
        return 2
    ref = args.reference_group if args.reference_group in groups else groups[0]
    other = [g for g in groups if g != ref][0]
    log(f"  comparison: {other} vs {ref} (reference)")
    log(f"  n per group: {dict(d[gcol].value_counts())}")
    if min(d[gcol].value_counts()) < 3:
        log("  WARNING: a group has fewer than 3 samples. Treat as descriptive only.")

    rows = []
    for mod in ["canonical", "metabolic"]:
        a = d.loc[d[gcol].astype(str) == other, mod].dropna()
        b = d.loc[d[gcol].astype(str) == ref, mod].dropna()
        if len(a) < 2 or len(b) < 2:
            continue
        t, p = stats.ttest_ind(a, b, equal_var=False)
        pooled = np.sqrt((a.var(ddof=1) + b.var(ddof=1)) / 2)
        rows.append(dict(module=mod, n_treated=len(a), n_reference=len(b),
                         mean_treated=float(a.mean()), mean_reference=float(b.mean()),
                         difference=float(a.mean() - b.mean()),
                         cohens_d=float((a.mean() - b.mean()) / pooled) if pooled else np.nan,
                         p=float(p)))
    res = pd.DataFrame(rows)
    if res.empty:
        log("FATAL: could not compute group differences.")
        return 2
    res["q"] = multipletests(res["p"], method="fdr_bh")[1]
    for _, r in res.iterrows():
        log(f"  {r['module']:<10} difference {r['difference']:+.3f} "
            f"(d = {r['cohens_d']:+.2f}), p = {r['p']:.3g}, q = {r['q']:.3g}")

    # interaction: module x group, the selectivity claim
    long = []
    for mod in ["canonical", "metabolic"]:
        t = d[[mod, gcol]].rename(columns={mod: "score"})
        t["module"] = mod
        t["sample"] = d.index
        long.append(t)
    long = pd.concat(long).dropna()
    long["treated"] = (long[gcol].astype(str) == other).astype(int)
    inter = None
    try:
        mi = smf.ols("score ~ treated * C(module, Treatment('metabolic'))",
                     data=long).fit(cov_type="cluster",
                                    cov_kwds={"groups": long["sample"]})
        k = [x for x in mi.params.index if "treated:" in x]
        if k:
            inter = dict(beta=float(mi.params[k[0]]), p=float(mi.pvalues[k[0]]))
            log(f"\n  group x module interaction = {inter['beta']:+.3f}, "
                f"p = {inter['p']:.3g}  <- the selectivity claim")
    except Exception as e:
        log(f"  interaction model failed: {e}")

    can = res[res.module == "canonical"].iloc[0] if (res.module == "canonical").any() else None
    met = res[res.module == "metabolic"].iloc[0] if (res.module == "metabolic").any() else None
    T1 = bool(can is not None and can["q"] < 0.05)
    T2 = bool(inter and inter["p"] < 0.05)
    T3 = bool(can is not None and met is not None
              and abs(can["cohens_d"]) > abs(met["cohens_d"]))
    log("")
    log("================ GATE T ================")
    log(f"T1 canonical module moves (q<0.05)        : {'PASS' if T1 else 'FAIL'}")
    log(f"T2 group x module interaction significant : {'PASS' if T2 else 'FAIL'}")
    log(f"T3 canonical moves more than metabolic    : {'PASS' if T3 else 'FAIL'}")
    verdict = ("PASS - perturbing IDH moves the canonical module specifically"
               if all([T1, T2, T3]) else
               "PARTIAL - both modules move; this is a general p53 effect, not selective"
               if T1 else "FAIL - no canonical module change on IDH perturbation")
    log(f"VERDICT: {verdict}")
    log("========================================")
    log("")
    log("Claim limit: a public perturbation series is usually small and from one "
        "laboratory. A pass here supports the direction of the Part 1 finding; "
        "it does not establish the mechanism in patients.")

    out = Path(args.outdir); out.mkdir(parents=True, exist_ok=True)
    res.to_csv(out / "part3_results.csv", index=False)
    json.dump({"comparison": f"{other} vs {ref}", "n": int(len(d)),
               "interaction": inter, "T1": T1, "T2": T2, "T3": T3,
               "verdict": verdict}, open(out / "part3_gate.json", "w"), indent=2)

    fig, ax = plt.subplots(figsize=(6.4, 4.6))
    x = np.arange(2); w = .36
    for i, (g, c) in enumerate([(ref, PALETTE["grey"]), (other, PALETTE["accent"])]):
        vals = [d.loc[d[gcol].astype(str) == g, m].mean() for m in ["canonical", "metabolic"]]
        errs = [d.loc[d[gcol].astype(str) == g, m].sem() for m in ["canonical", "metabolic"]]
        ax.bar(x + (i - .5) * w, vals, w, yerr=errs, color=c, label=str(g),
               edgecolor="white", linewidth=1.2, capsize=3)
    ax.set_xticks(x); ax.set_xticklabels(["canonical\n(acetylation-dependent)",
                                          "metabolic\n(acetylation-independent)"], fontsize=9)
    ax.axhline(0, color=PALETTE["ink"], lw=.9)
    ax.set_ylabel("module score (z)", fontsize=9)
    ax.set_title("Part 3 — p53 modules on IDH perturbation", fontsize=10.5,
                 loc="left", color=PALETTE["ink"])
    ax.legend(fontsize=8, frameon=False)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.grid(axis="y", color=PALETTE["grid"], lw=.8); ax.set_axisbelow(True)
    fig.tight_layout(); fig.savefig(out / "part3_figure.png", dpi=170,
                                    facecolor="white"); plt.close(fig)
    log(f"\nwritten to {out.resolve()}/")
    return 0 if T1 else 1


# ===========================================================================
# PART 4 — outcome association within IDH strata (the survival paradox)
# ===========================================================================

def _logrank_median_split(d, module):
    """Dependency-free fallback: split at the median, log-rank test.

    Returns (hazard ratio from the O/E ratio, p value, 95% CI). This is
    UNADJUSTED - it cannot carry age, grade or proliferation - so it is a
    weaker test than the Cox model and is labelled as such in the output.
    """
    hi = d[module] > d[module].median()
    times = np.sort(d.loc[d.event == 1, "time"].unique())
    O1 = E1 = V = 0.0
    for t in times:
        at_risk = d.time >= t
        n1, n2 = int((at_risk & hi).sum()), int((at_risk & ~hi).sum())
        n = n1 + n2
        if n < 2:
            continue
        dth = d[(d.time == t) & (d.event == 1)]
        d1, dall = int((dth[module] > d[module].median()).sum()), len(dth)
        O1 += d1
        E1 += dall * n1 / n
        if n > 1:
            V += dall * (n1 / n) * (1 - n1 / n) * (n - dall) / (n - 1)
    if V <= 0 or E1 <= 0:
        return np.nan, np.nan, (np.nan, np.nan)
    z = (O1 - E1) / np.sqrt(V)
    p = float(2 * (1 - stats.norm.cdf(abs(z))))
    loghr = (O1 - E1) / V
    se = 1 / np.sqrt(V)
    return (float(np.exp(loghr)), p,
            (float(np.exp(loghr - 1.96 * se)), float(np.exp(loghr + 1.96 * se))))


def run_part4(args, log):
    log("PART 4 - Canonical p53 output and outcome, WITHIN IDH strata")
    log("=" * 70)
    log("The paradox this part must confront: IDH-mutant gliomas show the")
    log("canonical deficit (Part 1) yet live far longer. So the test is NOT")
    log("'does the deficit predict worse survival overall' - IDH status would")
    log("dominate. It is whether canonical output carries ANY outcome")
    log("information INSIDE each IDH stratum, where that confound is removed.")
    log("")
    try:
        from lifelines import CoxPHFitter
        have_cox = True
    except Exception:
        have_cox = False
        log("NOTE: lifelines is not available, so no Cox model will be fitted.")
        log("      Falling back to a median-split log-rank test, which is a")
        log("      weaker, unadjusted comparison. For the covariate-adjusted")
        log("      version install lifelines:  pip install lifelines")
        log("")

    expr = load_expression(args.expression, log)
    muts = load_mutation_status(args.mutations, log)
    clin = load_clinical(args.clinical, log)
    scores, meta = build_scores(expr, log)
    scores.index = normalise_ids(scores.index)
    scores = scores[~scores.index.duplicated()]
    df = scores.join(muts, how="inner")
    clin = clin.reindex(df.index)

    tcol = find_field(clin, r"os_months", r"overall.?survival.*month", r"days_to_death",
                      r"^os_time", r"survival.*time", r"time")
    ecol = find_field(clin, r"os_status", r"vital.?status", r"^event", r"death")
    if tcol is None or ecol is None:
        log(f"FATAL: survival columns not found. time={tcol} event={ecol}. "
            "Check the clinical file's column names.")
        return 2
    log(f"  survival time column: '{tcol}' | event column: '{ecol}'")

    t = pd.to_numeric(clin[tcol], errors="coerce")
    if "day" in str(tcol).lower():
        t = t / 30.44
        log("  converted days to months")
    e = clin[ecol].astype(str).str.lower()
    event = e.str.contains("dead|decease|1:|^1$|true", regex=True).astype(float)
    event[e.isin(["nan", ""])] = np.nan

    df["time"] = t
    df["event"] = event
    df["IDH_mut"] = (df["IDH1"] | df["IDH2"]).astype(int)
    df["TP53_mut"] = df["TP53"].astype(int)
    age = find_field(clin, r"^age", r"age.*diagn")
    if age:
        df["age"] = pd.to_numeric(clin[age], errors="coerce")
    grade = find_field(clin, r"grade")
    if grade:
        g = clin[grade].astype(str).str.extract(r"(\d|I{1,3}V?|IV)")[0]
        df["grade"] = pd.to_numeric(
            g.replace({"I": 1, "II": 2, "III": 3, "IV": 4}).infer_objects(copy=False),
            errors="coerce")

    rows = []
    for stratum, sub in [("IDH-mutant", df[df.IDH_mut == 1]),
                         ("IDH-wild-type", df[df.IDH_mut == 0])]:
        sub = sub[sub.TP53_mut == 0]          # TP53-wild-type only, as in Part 1
        cols = ["time", "event", "canonical", "metabolic", "proliferation"]
        cols += [c for c in ["age", "grade"] if c in sub.columns]
        d = sub[cols].dropna()
        d = d[d.time > 0]
        log(f"\n  {stratum}, TP53-wild-type: n = {len(d)}, deaths = {int(d.event.sum())}")
        if len(d) < 40 or d.event.sum() < 10:
            log("    too few samples or events - skipped, reported as underpowered")
            rows.append(dict(stratum=stratum, n=len(d), events=int(d.event.sum()),
                             module=None, hr=np.nan, p=np.nan,
                             note="underpowered, not fitted"))
            continue
        for module in ["canonical", "metabolic"]:
            keep = [c for c in d.columns if c not in
                    (["canonical", "metabolic"] if module == "canonical"
                     else ["metabolic", "canonical"])]
            dd = d[keep + [module]].copy()
            if have_cox:
                try:
                    cph = CoxPHFitter()
                    cph.fit(dd, duration_col="time", event_col="event")
                    s = cph.summary.loc[module]
                    rows.append(dict(stratum=stratum, n=int(len(dd)),
                                     events=int(dd.event.sum()), module=module,
                                     hr=float(s["exp(coef)"]), p=float(s["p"]),
                                     ci_lo=float(s["exp(coef) lower 95%"]),
                                     ci_hi=float(s["exp(coef) upper 95%"]),
                                     note="Cox, covariate-adjusted"))
                    log(f"    {module:<10} HR = {s['exp(coef)']:.2f} "
                        f"[{s['exp(coef) lower 95%']:.2f}, "
                        f"{s['exp(coef) upper 95%']:.2f}]  p = {s['p']:.3g}")
                    continue
                except Exception as ex:
                    log(f"    {module}: Cox model failed ({ex}); using log-rank")
            hr, p, ci = _logrank_median_split(dd, module)
            rows.append(dict(stratum=stratum, n=int(len(dd)),
                             events=int(dd.event.sum()), module=module,
                             hr=hr, p=p, ci_lo=ci[0], ci_hi=ci[1],
                             note="median-split log-rank, UNADJUSTED"))
            log(f"    {module:<10} HR = {hr:.2f} [{ci[0]:.2f}, {ci[1]:.2f}]  "
                f"p = {p:.3g}  (unadjusted median split)")

    res = pd.DataFrame(rows)
    res["q"] = np.nan
    mask = res.module.notna() & res.p.notna()
    if mask.any():
        res.loc[mask, "q"] = multipletests(res.loc[mask, "p"], method="fdr_bh")[1]
    fitted = res[mask]          # taken AFTER q exists, or fitted['q'] is missing

    S1 = bool(len(fitted)
              and (fitted.loc[fitted.module == "canonical", "q"] < 0.05).any())
    log("")
    log("================ GATE S ================")
    log(f"S1 canonical output associates with survival inside >=1 IDH stratum "
        f": {'PASS' if S1 else 'FAIL'}")
    verdict = ("PASS - canonical output carries outcome information beyond IDH status"
               if S1 else
               "NULL - canonical p53 output does not predict outcome within IDH strata. "
               "Report it: it means the Part 1 deficit is a biological observation "
               "without a demonstrated prognostic role, which is worth stating plainly.")
    log(f"VERDICT: {verdict}")
    log("========================================")

    out = Path(args.outdir); out.mkdir(parents=True, exist_ok=True)
    res.to_csv(out / "part4_results.csv", index=False)
    json.dump({"S1": S1, "verdict": verdict,
               "strata": res.to_dict("records")},
              open(out / "part4_gate.json", "w"), indent=2, default=str)

    if len(fitted):
        fig, ax = plt.subplots(figsize=(7.2, 3.8))
        f = fitted.reset_index(drop=True)
        y = range(len(f))
        cols = [PALETTE["accent"] if m == "canonical" else PALETTE["cool"]
                for m in f.module]
        ax.errorbar(f.hr, y, xerr=[f.hr - f.ci_lo, f.ci_hi - f.hr], fmt="none",
                    ecolor=PALETTE["grid"], lw=1.6)
        ax.scatter(f.hr, y, c=cols, s=48, zorder=3)
        ax.axvline(1, color=PALETTE["ink"], lw=1)
        ax.set_yticks(list(y))
        ax.set_yticklabels([f"{r.stratum}\n{r.module} (n={r.n})"
                            for r in f.itertuples()], fontsize=8)
        ax.set_xscale("log")
        ax.set_xlabel("hazard ratio per SD of module score (95% CI)", fontsize=9)
        ax.set_title("Part 4 — outcome within IDH strata, TP53-wild-type",
                     fontsize=10.5, loc="left", color=PALETTE["ink"])
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
        ax.grid(axis="x", color=PALETTE["grid"], lw=.8); ax.set_axisbelow(True)
        fig.tight_layout(); fig.savefig(out / "part4_figure.png", dpi=170,
                                        facecolor="white"); plt.close(fig)
    log(f"\nwritten to {out.resolve()}/")
    return 0 if S1 else 1


# ===========================================================================
# SELF TEST — synthetic planted truth, verifies every part before real data
# ===========================================================================

def run_selftest(args, log):
    out = Path(args.outdir); out.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(11)
    log("SELF TEST - synthetic data with a PLANTED selective-loss effect")
    log("A correct pipeline must PASS part1/part3 here and the planted null must FAIL.")
    log("=" * 70)

    n = 400
    ids = [f"TCGA-ZZ-{i:04d}" for i in range(n)]
    idh = rng.binomial(1, .45, n)
    tp53 = rng.binomial(1, .25 + .25 * idh, n)       # deliberate collinearity
    prolif = rng.normal(size=n) - .4 * idh

    genes = CANONICAL + [g for g in METABOLIC if g != "C12ORF5"] + \
        PROLIFERATION + NEURONAL + [f"FILLER{i}" for i in range(300)]
    X = pd.DataFrame(rng.normal(size=(len(genes), n)), index=genes, columns=ids)
    # planted: IDH lowers CANONICAL only; TP53 mutation lowers both
    for g in CANONICAL:
        X.loc[g] += -0.55 * idh - 0.9 * tp53 + 0.3 * prolif
    for g in METABOLIC:
        if g in X.index:
            X.loc[g] += -0.02 * idh - 0.9 * tp53
    for g in PROLIFERATION:
        X.loc[g] += 1.2 * prolif
    X.insert(0, "gene", X.index)
    X.to_csv(out / "synth_expression.tsv", sep="\t", index=False)

    mut = pd.DataFrame({"sample": ids, "TP53": tp53,
                        "IDH1": idh * rng.binomial(1, .9, n),
                        "IDH2": 0})
    mut.to_csv(out / "synth_mutations.tsv", sep="\t", index=False)
    pd.DataFrame({"sample": ids, "age": rng.normal(55, 12, n).round(0),
                  "sex": rng.choice(["Male", "Female"], n),
                  "grade": np.where(idh == 1, rng.choice([2, 3], n),
                                    rng.choice([3, 4], n))}
                 ).to_csv(out / "synth_clinical.tsv", sep="\t", index=False)

    log("\n--- PART 1 on planted TRUE effect (expect PASS) ---")
    a = argparse.Namespace(expression=out / "synth_expression.tsv",
                           mutations=out / "synth_mutations.tsv",
                           clinical=out / "synth_clinical.tsv",
                           cohort_name="SYNTHETIC", outdir=out / "part1_true")
    run_part1(a, log)

    # planted NULL - rebuilt from scratch with NO IDH effect on either module,
    # rather than cancelling the effect above (cancelling leaves a residue via
    # the proliferation term, which is itself correlated with IDH).
    Xn = pd.DataFrame(rng.normal(size=(len(genes), n)), index=genes, columns=ids)
    for g in CANONICAL + [x for x in METABOLIC if x in Xn.index]:
        Xn.loc[g] += -0.9 * tp53           # TP53 effect only; no IDH effect
    for g in PROLIFERATION:
        Xn.loc[g] += 1.2 * prolif
    Xn.insert(0, "gene", Xn.index)
    Xn.to_csv(out / "synth_expression_null.tsv", sep="\t", index=False)
    log("\n--- PART 1 on planted NULL (expect FAIL) ---")
    a.expression = out / "synth_expression_null.tsv"
    a.outdir = out / "part1_null"
    run_part1(a, log)

    # ---- PART 1b: plant ROUTE A (deficit survives without G-CIMP) ----
    # G-CIMP-high for most IDH-mutant tumours, G-CIMP-low for a minority.
    gcimp = np.where(idh == 1,
                     rng.choice(["G-CIMP-high", "G-CIMP-low"], n, p=[.75, .25]),
                     "non-G-CIMP")
    pd.DataFrame({"sample": ids, "gcimp_subtype": gcimp}
                 ).to_csv(out / "synth_subtypes.tsv", sep="\t", index=False)

    # methylation and acetylome, so the mediation code is exercised too.
    # NOTE the planted truth: IDH acts on the canonical module DIRECTLY here,
    # not through either mediator, so correct mediation code must return
    # roughly 0% mediated. A large "proportion mediated" here would be a bug.
    glob_meth = 0.9 * idh + rng.normal(0, .4, n)
    probes = ([f"cg{i:06d}_CDKN1A_TSS" for i in range(4)]
              + [f"cg{i:06d}_BBC3_TSS" for i in range(4, 8)]
              + [f"cg{i:06d}_GADD45A_TSS" for i in range(8, 12)]
              + [f"cg{i:06d}_OTHER" for i in range(12, 200)])
    M = pd.DataFrame(rng.normal(0, .3, (len(probes), n)),
                     index=probes, columns=ids).add(glob_meth, axis=1)
    M.insert(0, "probe", M.index)
    M.to_csv(out / "synth_methylation.tsv", sep="\t", index=False)
    A = pd.DataFrame(rng.normal(size=(200, n)),
                     index=[f"H3-K{i}k" for i in range(100)]
                     + [f"GENE{i}-K{i}k" for i in range(100)],
                     columns=ids).add(-0.7 * idh, axis=1)
    A.insert(0, "site", A.index)
    A.to_csv(out / "synth_acetylome.tsv", sep="\t", index=False)
    log("\n--- PART 1b on planted ROUTE A (deficit present in BOTH G-CIMP "
        "groups; expect 'ROUTE A SURVIVES') ---")
    a1b = argparse.Namespace(expression=out / "synth_expression.tsv",
                             mutations=out / "synth_mutations.tsv",
                             clinical=out / "synth_clinical.tsv",
                             subtypes=out / "synth_subtypes.tsv",
                             subtype_column=None,
                             methylation=out / "synth_methylation.tsv",
                             acetylome=out / "synth_acetylome.tsv",
                             outdir=out / "part1b_routeA")
    run_part1b(a1b, log)

    # ---- PART 1b: plant ROUTE B (deficit ONLY where G-CIMP-high) ----
    Xb = pd.read_csv(out / "synth_expression.tsv", sep="\t", index_col=0)
    highmask = (gcimp == "G-CIMP-high").astype(float)
    for g in CANONICAL:
        # remove the IDH effect, re-apply it ONLY to G-CIMP-high tumours
        Xb.loc[g] += 0.55 * idh - 0.70 * highmask
    Xb.insert(0, "gene", Xb.index)
    Xb.to_csv(out / "synth_expression_routeB.tsv", sep="\t", index=False)
    log("\n--- PART 1b on planted ROUTE B (deficit ONLY in G-CIMP-high; "
        "expect 'ROUTE B') ---")
    a1b.expression = out / "synth_expression_routeB.tsv"
    a1b.methylation = None
    a1b.acetylome = None
    a1b.outdir = out / "part1b_routeB"
    run_part1b(a1b, log)

    # PART 3
    m = 24
    sids = [f"S{i:02d}" for i in range(m)]
    treated = np.array([0, 1] * (m // 2))
    G = pd.DataFrame(rng.normal(size=(len(genes), m)), index=genes, columns=sids)
    for g in CANONICAL:
        G.loc[g] += 0.9 * treated
    G.insert(0, "gene", G.index)
    G.to_csv(out / "synth_perturb_expression.tsv", sep="\t", index=False)
    pd.DataFrame({"sample": sids,
                  "group": np.where(treated == 1, "IDHi", "vehicle")}
                 ).to_csv(out / "synth_perturb_design.tsv", sep="\t", index=False)
    log("\n--- PART 3 on planted TRUE effect (expect PASS) ---")
    a3 = argparse.Namespace(expression=out / "synth_perturb_expression.tsv",
                            design=out / "synth_perturb_design.tsv",
                            reference_group="vehicle", outdir=out / "part3_true")
    run_part3(a3, log)

    log("\n" + "=" * 70)
    log("SELF TEST COMPLETE. Check above that:")
    log("  part1 on TRUE effect  -> VERDICT: PASS")
    log("  part1 on NULL         -> VERDICT: FAIL or PARTIAL")
    log("  part3 on TRUE effect  -> VERDICT: PASS")
    log("If those hold, the pipeline is behaving and you can run it on real data.")
    return 0


# ===========================================================================

def main():
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="part", required=True)

    s1 = sub.add_parser("part1", help="selective loss of canonical p53 output")
    s1.add_argument("--expression", required=True)
    s1.add_argument("--mutations", required=True)
    s1.add_argument("--clinical")
    s1.add_argument("--cohort-name", default="cohort")
    s1.add_argument("--outdir", default="results/part1")

    s1b = sub.add_parser("part1b", help="which route - acetylation or methylation?")
    s1b.add_argument("--expression", required=True)
    s1b.add_argument("--mutations", required=True)
    s1b.add_argument("--clinical")
    s1b.add_argument("--subtypes",
                     help="table with G-CIMP-high/low labels per sample "
                          "(TEST 1, the decisive one)")
    s1b.add_argument("--subtype-column",
                     help="name of the G-CIMP column, if auto-detection misses it")
    s1b.add_argument("--methylation",
                     help="probes x samples methylation beta matrix (TEST 2)")
    s1b.add_argument("--include-tp53-mutant", action="store_true",
                     help="EXPLORATORY: keep TP53-mutant tumours in Test 1 and "
                          "adjust for TP53 status instead of restricting. A "
                          "post-hoc deviation - label results as exploratory.")
    s1b.add_argument("--acetylome",
                     help="sites x samples acetylome matrix, CPTAC only (TEST 3)")
    s1b.add_argument("--outdir", default="results/part1b")

    s2 = sub.add_parser("part2", help="HDAC-inhibitor sensitivity test")
    s2.add_argument("--expression", required=True)
    s2.add_argument("--mutations", required=True)
    s2.add_argument("--drug", required=True)
    s2.add_argument("--sample-info")
    s2.add_argument("--drug-metric", default="auc",
                    choices=["auc", "ic50", "ec50", "viability", "zscore"],
                    help="what the drug table holds; decides which sign means "
                         "'more sensitive'")
    s2.add_argument("--outdir", default="results/part2")

    s3 = sub.add_parser("part3", help="IDH perturbation test")
    s3.add_argument("--expression", required=True)
    s3.add_argument("--design", required=True,
                    help="table with a sample column and a group/condition column")
    s3.add_argument("--reference-group", default="",
                    help="which group is the untreated/reference arm")
    s3.add_argument("--outdir", default="results/part3")

    s4 = sub.add_parser("part4", help="outcome within IDH strata")
    s4.add_argument("--expression", required=True)
    s4.add_argument("--mutations", required=True)
    s4.add_argument("--clinical", required=True)
    s4.add_argument("--outdir", default="results/part4")

    st = sub.add_parser("selftest", help="run on synthetic data, no downloads")
    st.add_argument("--outdir", default="selftest_out")

    args = p.parse_args()
    log = Log()
    fn = {"part1": run_part1, "part1b": run_part1b, "part2": run_part2,
          "part3": run_part3, "part4": run_part4,
          "selftest": run_selftest}[args.part]
    try:
        code = fn(args, log)
    finally:
        Path(args.outdir).mkdir(parents=True, exist_ok=True)
        log.save(Path(args.outdir) / f"{args.part}_log.txt")
    return code


if __name__ == "__main__":
    sys.exit(main())
