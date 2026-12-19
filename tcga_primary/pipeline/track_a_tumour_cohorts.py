#!/usr/bin/env python3
"""
TRACK A - Tumour cohorts (TCGA + GLASS)

Data: the cBioPortal lgggbm_tcga_pub download, TCGA 450k methylation, and GLASS
via Synapse. Nothing here needs DepMap, CPTAC or GEO, so you never wait on your
partner for a file.

THIS IS THE CRITICAL PATH. part1 is the primary result of the whole project and
Track B's replication is judged against it. Run part1 first and send your
partner the verdict the same day - but NOT the effect size, so their
replication stays blind.

  part1     Selective loss of canonical p53 output      [THE primary result]
  part1b    Which route does IDH use - acetylation or DNA methylation?
  pergene   The 5 genes the 3KR paper ACTUALLY tested, one by one
  part4     Does canonical output relate to outcome within IDH strata?
  selftest  Synthetic planted-truth data, no downloads

  python3 track_a_tumour_cohorts.py selftest --outdir selftest_out

See README_SPLIT.md for the files to download and the handoffs.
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
# SHARED CONTRACT - MUST BE IDENTICAL IN BOTH TRACK SCRIPTS
# ---------------------------------------------------------------------------
# Track A and Track B produce scores that get compared and pooled. If the gene
# modules or the scoring method differ between the two laptops, the numbers are
# not comparable and the comparison is meaningless.
#
# Both scripts print a CONTRACT HASH at startup. Before either of you reports a
# result, check your partner's hash matches yours. If it does not, one script
# has been edited - stop and reconcile before going further.
# ===========================================================================

# ===========================================================================
# GENE MODULES - pre-specified, never edited after seeing results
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


def contract_hash():
    """Fingerprint of the shared analysis contract. Must match across tracks."""
    import hashlib
    payload = "|".join([
        "CANONICAL=" + ",".join(CANONICAL),
        "METABOLIC=" + ",".join(METABOLIC),
        "PROLIFERATION=" + ",".join(PROLIFERATION),
        "NEURONAL=" + ",".join(NEURONAL),
        "scoring=mean_of_per_gene_zscores_across_samples",
        "primary_restriction=TP53_wildtype",
        "errors=HC3",
        "multiple_testing=BH_across_all_tests",
        "contract_version=1.0",
    ])
    return hashlib.sha256(payload.encode()).hexdigest()[:12]


def print_contract(log, track):
    log("=" * 70)
    log(f"  {track}")
    log(f"  CONTRACT HASH: {contract_hash()}")
    log("  Your partner's script must print this SAME hash. If it does not,")
    log("  one of the two files has been edited and your results are not")
    log("  comparable. Reconcile before reporting anything.")
    log("=" * 70)
    log("")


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


def _synth_cohort(out, rng, n=400):
    """Synthetic tumour cohort with a PLANTED selective-loss effect."""
    ids = [f"TCGA-ZZ-{i:04d}" for i in range(n)]
    idh = rng.binomial(1, .45, n)
    tp53 = rng.binomial(1, .25 + .25 * idh, n)      # deliberate collinearity
    prolif = rng.normal(size=n) - .4 * idh
    genes = (CANONICAL + [g for g in METABOLIC if g != "C12ORF5"]
             + PROLIFERATION + NEURONAL + [f"FILLER{i}" for i in range(300)])
    X = pd.DataFrame(rng.normal(size=(len(genes), n)), index=genes, columns=ids)
    for g in CANONICAL:
        X.loc[g] += -0.55 * idh - 0.9 * tp53 + 0.3 * prolif
    for g in METABOLIC:
        if g in X.index:
            X.loc[g] += -0.02 * idh - 0.9 * tp53
    for g in PROLIFERATION:
        X.loc[g] += 1.2 * prolif
    Xo = X.copy(); Xo.insert(0, "gene", Xo.index)
    Xo.to_csv(out / "synth_expression.tsv", sep="\t", index=False)
    pd.DataFrame({"sample": ids, "TP53": tp53,
                  "IDH1": idh * rng.binomial(1, .9, n), "IDH2": 0}
                 ).to_csv(out / "synth_mutations.tsv", sep="\t", index=False)
    pd.DataFrame({"sample": ids, "age": rng.normal(55, 12, n).round(0),
                  "sex": rng.choice(["Male", "Female"], n),
                  "grade": np.where(idh == 1, rng.choice([2, 3], n),
                                    rng.choice([3, 4], n))}
                 ).to_csv(out / "synth_clinical.tsv", sep="\t", index=False)
    return ids, idh, tp53, prolif, genes, X


def run_selftest_a(args, log):
    out = Path(args.outdir); out.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(11)
    log("TRACK A SELF TEST - synthetic data with planted truth")
    log("A correct pipeline PASSES the planted effect and FAILS the planted null.")
    log("=" * 70)
    ids, idh, tp53, prolif, genes, X = _synth_cohort(out, rng)
    n = len(ids)

    log("\n--- PART 1 on planted TRUE effect (expect PASS) ---")
    a = argparse.Namespace(expression=out / "synth_expression.tsv",
                           mutations=out / "synth_mutations.tsv",
                           clinical=out / "synth_clinical.tsv",
                           cohort_name="SYNTHETIC", outdir=out / "part1_true")
    run_part1(a, log)

    Xn = pd.DataFrame(rng.normal(size=(len(genes), n)), index=genes, columns=ids)
    for g in CANONICAL + [x for x in METABOLIC if x in Xn.index]:
        Xn.loc[g] += -0.9 * tp53                 # TP53 only, NO IDH effect
    for g in PROLIFERATION:
        Xn.loc[g] += 1.2 * prolif
    Xn.insert(0, "gene", Xn.index)
    Xn.to_csv(out / "synth_expression_null.tsv", sep="\t", index=False)
    log("\n--- PART 1 on planted NULL (expect FAIL) ---")
    a.expression = out / "synth_expression_null.tsv"; a.outdir = out / "part1_null"
    run_part1(a, log)

    gcimp = np.where(idh == 1,
                     rng.choice(["G-CIMP-high", "G-CIMP-low"], n, p=[.75, .25]),
                     "non-G-CIMP")
    pd.DataFrame({"sample": ids, "gcimp_subtype": gcimp}
                 ).to_csv(out / "synth_subtypes.tsv", sep="\t", index=False)
    glob_meth = 0.9 * idh + rng.normal(0, .4, n)
    probes = ([f"cg{i:06d}_CDKN1A_TSS" for i in range(4)]
              + [f"cg{i:06d}_BBC3_TSS" for i in range(4, 8)]
              + [f"cg{i:06d}_GADD45A_TSS" for i in range(8, 12)]
              + [f"cg{i:06d}_OTHER" for i in range(12, 200)])
    M = pd.DataFrame(rng.normal(0, .3, (len(probes), n)),
                     index=probes, columns=ids).add(glob_meth, axis=1)
    M.insert(0, "probe", M.index)
    M.to_csv(out / "synth_methylation.tsv", sep="\t", index=False)

    log("\n--- PART 1b on planted ROUTE A (expect 'ROUTE A SURVIVES') ---")
    a1b = argparse.Namespace(expression=out / "synth_expression.tsv",
                             mutations=out / "synth_mutations.tsv",
                             clinical=out / "synth_clinical.tsv",
                             subtypes=out / "synth_subtypes.tsv",
                             subtype_column=None,
                             methylation=out / "synth_methylation.tsv",
                             acetylome=None, outdir=out / "part1b_routeA")
    run_part1b(a1b, log)

    Xb = pd.read_csv(out / "synth_expression.tsv", sep="\t", index_col=0)
    highmask = (gcimp == "G-CIMP-high").astype(float)
    for g in CANONICAL:
        Xb.loc[g] += 0.55 * idh - 0.70 * highmask
    Xb.insert(0, "gene", Xb.index)
    Xb.to_csv(out / "synth_expression_routeB.tsv", sep="\t", index=False)
    log("\n--- PART 1b on planted ROUTE B (expect 'ROUTE B') ---")
    a1b.expression = out / "synth_expression_routeB.tsv"
    a1b.methylation = None; a1b.outdir = out / "part1b_routeB"
    run_part1b(a1b, log)

    can = X.loc[CANONICAL].apply(lambda r: (r - r.mean()) / r.std(), axis=1).mean()
    risk = -0.8 * can.values + 1.5 * (1 - idh)
    t = rng.exponential(np.exp(-risk) * 40); cens = rng.exponential(60, n)
    pd.DataFrame({"sample": ids, "OS_MONTHS": np.minimum(t, cens).round(1),
                  "OS_STATUS": np.where(t <= cens, "1:DECEASED", "0:LIVING"),
                  "age": rng.normal(55, 12, n).round(0),
                  "grade": np.where(idh == 1, 2, 4)}
                 ).to_csv(out / "synth_clinical_surv.tsv", sep="\t", index=False)
    log("\n--- PART 4 on planted survival effect ---")
    a4 = argparse.Namespace(expression=out / "synth_expression.tsv",
                            mutations=out / "synth_mutations.tsv",
                            clinical=out / "synth_clinical_surv.tsv",
                            outdir=out / "part4")
    run_part4(a4, log)

    log("\n" + "=" * 70)
    log("TRACK A SELF TEST COMPLETE. Confirm above:")
    log("  part1  TRUE  -> VERDICT: PASS")
    log("  part1  NULL  -> VERDICT: FAIL")
    log("  part1b ROUTE A -> ROUTE A SURVIVES")
    log("  part1b ROUTE B -> ROUTE B")
    log("If any of those is wrong, do not run on real data.")
    return 0


def main():
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="part", required=True)

    s1 = sub.add_parser("part1", help="selective loss of canonical p53 output")
    s1.add_argument("--expression", required=True)
    s1.add_argument("--mutations", required=True)
    s1.add_argument("--clinical")
    s1.add_argument("--cohort-name", default="cohort")
    s1.add_argument("--modules", default="default", choices=["default", "3kr"],
                    help="'3kr' uses ONLY the genes Jiang et al. tested in the "
                         "mutant (CDKN1A,BBC3 vs TIGAR,MDM2,SLC7A11) with "
                         "SLC7A11 sign-flipped. The properly evidenced version.")
    s1.add_argument("--outdir", default="results/part1")

    s1b = sub.add_parser("part1b", help="which route - acetylation or methylation?")
    s1b.add_argument("--expression", required=True)
    s1b.add_argument("--mutations", required=True)
    s1b.add_argument("--clinical")
    s1b.add_argument("--subtypes", help="table with G-CIMP-high/low labels (TEST 1)")
    s1b.add_argument("--subtype-column")
    s1b.add_argument("--methylation", help="probes x samples beta matrix (TEST 2)")
    s1b.add_argument("--include-tp53-mutant", action="store_true",
                     help="EXPLORATORY: adjust for TP53 instead of restricting")
    s1b.add_argument("--acetylome", help="TEST 3 - Track B runs this one, not you")
    s1b.add_argument("--outdir", default="results/part1b")

    s4 = sub.add_parser("part4", help="outcome within IDH strata")
    s4.add_argument("--expression", required=True)
    s4.add_argument("--mutations", required=True)
    s4.add_argument("--clinical", required=True)
    s4.add_argument("--outdir", default="results/part4")

    sg = sub.add_parser("pergene", help="the 5 genes the 3KR paper tested")
    sg.add_argument("--expression", required=True)
    sg.add_argument("--mutations", required=True)
    sg.add_argument("--clinical")
    sg.add_argument("--outdir", default="results/pergene")

    st = sub.add_parser("selftest", help="synthetic data, no downloads")
    st.add_argument("--outdir", default="selftest_out")

    args = p.parse_args()
    log = Log()
    print_contract(log, "TRACK A - Tumour cohorts (TCGA + GLASS)")
    fn = {"part1": run_part1, "part1b": run_part1b, "part4": run_part4,
          "pergene": run_pergene, "selftest": run_selftest_a}[args.part]
    try:
        code = fn(args, log)
    finally:
        Path(args.outdir).mkdir(parents=True, exist_ok=True)
        log.save(Path(args.outdir) / f"trackA_{args.part}_log.txt")
    return code



if __name__ == "__main__":
    sys.exit(main())
