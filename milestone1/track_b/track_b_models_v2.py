#!/usr/bin/env python3
"""
TRACK B - Measured acetylation and model systems (CPTAC + DepMap + GEO)

v1.1 (Zaina): fixes vs v1.0 - (1) interaction = OLS on per-sample contrast
(canonical - metabolic) with all covariates, HC3; the v1.0 stacked model shared
covariate slopes across modules so the interaction was effectively unadjusted.
(2) IDH = hotspot only (IDH1 R132, IDH2 R140/R172) when protein changes exist.
(3) expression orientation decided by known gene symbols, not gene-likeness.
(4) sample IDs: CPTAC _T suffix and dotted TCGA barcodes normalised.
(5) gene matching case-insensitive (v1.0 upper-cased the matrix, so C12orf5/TIGAR was never found).
Gene modules UNCHANGED.

Data: CPTAC GBM from LinkedOmics, DepMap, and a GEO perturbation series.
Nothing here needs the TCGA download or Synapse, so you never wait on your
partner for a file.

RUN `replicate` BLIND - before your partner tells you Track A's effect size. A
replication run knowing the answer is worth much less, and you cannot un-know
it afterwards.

  replicate  Part 1 re-run in CPTAC GBM, the independent cohort
  mediation  Does MEASURED acetylation carry the IDH effect? (Part 1b TEST 3)
  part2      Does low canonical output predict HDAC-inhibitor sensitivity?
  part3      Does perturbing IDH move the canonical module specifically?
  selftest   Synthetic planted-truth data, no downloads

  python3 track_b_models.py selftest --outdir selftest_out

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

# ---------------------------------------------------------------------------
# v2: gene lists are NOT typed here. They are loaded from the locked contract
# file milestone2/gene_sets_v2.json (contract v2, hash 51d6d7c4d5b6).
# Set the environment variable GENE_SETS_JSON to point elsewhere if needed.
# ---------------------------------------------------------------------------
import json as _json, os as _os

def _find_gene_sets():
    env = _os.environ.get("GENE_SETS_JSON")
    if env:
        return Path(env)
    here = Path(__file__).resolve()
    for parent in [here.parent] + list(here.parents):
        cand = parent / "milestone2" / "gene_sets_v2.json"
        if cand.exists():
            return cand
        cand = parent / "gene_sets_v2.json"
        if cand.exists():
            return cand
    raise FileNotFoundError("gene_sets_v2.json not found; set GENE_SETS_JSON=/path/to/gene_sets_v2.json")

GENE_SETS_PATH = _find_gene_sets()
GENE_SETS = _json.load(open(GENE_SETS_PATH))
ALIASES = {k.upper(): [a.upper() for a in v] for k, v in GENE_SETS.get("gene_aliases", {}).items()}
SIGNS = {}
for _s in GENE_SETS["sets"].values():
    for _g, _sign in _s["genes"].items():
        SIGNS[_g.upper()] = int(_sign)
CANONICAL = list(GENE_SETS["sets"]["canonical"]["genes"])
METABOLIC = list(GENE_SETS["sets"]["metabolic"]["genes"])
PROLIFERATION = list(GENE_SETS["sets"]["proliferation"]["genes"])
NEURONAL = list(GENE_SETS["sets"]["neuronal"]["genes"])

PALETTE = {"ink": "#16202C", "muted": "#6A7179", "accent": "#B4531A",
           "cool": "#1F6B6B", "grey": "#8E9BA8", "grid": "#E7E2D8"}


def contract_hash():
    """Fingerprint of the locked gene-set file (contract v2). Must match across analysts."""
    import hashlib
    canon = _json.dumps(GENE_SETS, indent=2, sort_keys=True)
    return hashlib.sha256(canon.encode()).hexdigest()[:12]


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
    """Read csv/tsv/txt, sniffing the delimiter."""
    path = str(path)
    sep = "\t"
    with open(path, "r", errors="replace") as fh:
        head = fh.readline()
    if head.count(",") > head.count("\t"):
        sep = ","
    return pd.read_csv(path, sep=sep, low_memory=False)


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

    known = set(g.upper() for g in CANONICAL + METABOLIC + PROLIFERATION + NEURONAL)
    row_score = len(known & set(map(str.upper, map(str, df.index))))
    col_score = len(known & set(map(str.upper, map(str, df.columns))))
    if col_score > row_score:
        log(f"  expression matrix looked samples x genes - transposed it "
            f"(known module genes found: rows {row_score} vs cols {col_score})")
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
    log(f"  {label}: {df.shape[0]} features x {df.shape[1]} samples, "
        f"{len(known & set(df.columns))} matching our cohort")
    return df


def normalise_ids(idx):
    """TCGA barcodes vary in length between files; cut to the patient stem."""
    s = pd.Series([str(i).strip() for i in idx])
    s = s.str.replace(r"^(TCGA)\.", r"\1-", regex=True)
    s = s.where(~s.str.match(r"^TCGA-"), s.str.replace(".", "-", regex=False))
    s = s.str.replace(r"_T$", "", regex=True)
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
        pcol = next((cols[c] for c in ["hgvsp_short", "protein_change", "proteinchange", "hgvsp", "amino_acid_change"] if c in cols), None)
        if pcol:
            d["_prot"] = df.loc[d.index, pcol].astype(str)
            hot = {"IDH1": r"R132", "IDH2": r"R140|R172"}
            drop_idx = d.index[d["_gene"].isin(hot) & ~d.apply(lambda r: bool(re.search(hot.get(r["_gene"], "."), r["_prot"])) if r["_gene"] in hot else True, axis=1)]
            if len(drop_idx):
                log(f"  IDH non-hotspot variants ignored: {len(drop_idx)} "
                    f"{list(d.loc[drop_idx, '_prot'])}")
            d = d.drop(index=drop_idx)
        else:
            log("  no protein-change column: IDH called from any non-silent variant")
        out = pd.DataFrame(index=sorted(d["_sample"].unique()))
        for g in genes:
            out[g] = out.index.isin(set(d.loc[d["_gene"] == g, "_sample"]))
        log(f"  mutations (MAF): {out.shape[0]} samples; "
            + ", ".join(f"{g} mut {int(out[g].sum())}" for g in genes))
        return out

    # --- wide status table: samples x genes (or genes x samples) ---
    first = df.columns[0]
    if df[first].astype(str).str.upper().isin(list(genes)).sum() >= 1 and \
            not any(str(c).upper() in genes for c in df.columns):
        df = df.set_index(first).T.reset_index()
        df = df.rename(columns={"index": "_sample_"})
        first = df.columns[0]
        log("  mutation table was genes x samples - transposed")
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


def module_score(expr, genes, log, label):
    """Mean of per-gene z-scores across samples, each gene multiplied by its
    contract sign (e.g. SLC7A11 = -1 because p53 represses it). Gene aliases
    from the contract (TIGAR -> C12orf5) are used only if the main symbol is absent."""
    present, missing, rows, signs = [], [], [], []
    for g in genes:
        G = g.upper()
        hit = G if G in expr.index else next((a for a in ALIASES.get(G, []) if a in expr.index), None)
        if hit is None:
            missing.append(g)
            continue
        present.append(g if hit == G else f"{g}({hit})")
        rows.append(hit)
        signs.append(SIGNS.get(G, 1))
    if not rows:
        log(f"  ERROR: no genes of the {label} module found in the expression matrix")
        return None, present, missing
    z = zscore_rows(expr.loc[rows])
    z = z.mul(pd.Series(signs, index=z.index), axis=0)
    sc = z.mean(axis=0)
    flipped = [p for p, s in zip(present, signs) if s < 0]
    log(f"  {label}: {len(present)}/{len(genes)} genes used {present}"
        + (f"; sign-flipped {flipped}" if flipped else "")
        + (f"; missing {missing}" if missing else ""))
    return sc, present, missing


def build_scores(expr, log):
    out = {}
    out["canonical"], c_in, c_out = module_score(expr, CANONICAL, log, "canonical module")
    out["metabolic"], m_in, m_out = module_score(expr, METABOLIC, log, "metabolic module")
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


def run_part1(args, log):
    log("PART 1 - Selective loss of acetylation-dependent p53 output")
    log("=" * 70)
    log(f"cohort: {args.cohort_name}")
    log("")

    expr = load_expression(args.expression, log)
    muts = load_mutation_status(args.mutations, log)
    clin = load_clinical(args.clinical, log) if args.clinical else None

    scores, meta = build_scores(expr, log)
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
    n_idh_wt = int(wt.IDH_mut.sum())
    if n_idh_wt < 5:
        log(f"  WARNING: only {n_idh_wt} IDH-mutant tumour(s) among TP53-wild-type."
            " Robust SEs and p-values are NOT interpretable with this few;"
            " report the direction and the count only.")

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

    inter = None
    cc = [c for c in covs if c in wt.columns]
    d_int = wt[["canonical", "metabolic", "IDH_mut"] + cc].dropna().copy()
    d_int["contrast"] = d_int["canonical"] - d_int["metabolic"]
    if len(d_int) >= 30:
        formula = "contrast ~ IDH_mut" + "".join(f" + {c}" for c in cc)
        try:
            mi = smf.ols(formula, data=d_int).fit(cov_type="HC3")
            inter = dict(term="IDH_mut on (canonical - metabolic)",
                         beta=float(mi.params["IDH_mut"]), se=float(mi.bse["IDH_mut"]),
                         p=float(mi.pvalues["IDH_mut"]), n_obs=int(len(d_int)),
                         n_samples=int(len(d_int)))
            log(f"  interaction (canonical vs metabolic) = {inter['beta']:+.3f} "
                f"(SE {inter['se']:.3f}), p = {inter['p']:.3g}, "
                f"{inter['n_samples']} samples  [per-sample contrast, all covariates, HC3]")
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
    if int(wt.IDH_mut.sum()) < 5:
        P1 = P2 = False
    verdict = ("UNINTERPRETABLE - fewer than 5 IDH-mutant TP53-wild-type tumours; report direction and count only"
               if int(wt.IDH_mut.sum()) < 5 else
               "PASS - selective loss supported in this cohort; replicate before claiming"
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


def _synth_cohort(out, rng, n=400):
    """Synthetic tumour cohort with a PLANTED selective-loss effect."""
    ids = [f"TCGA-ZZ-{i:04d}" for i in range(n)]
    idh = rng.binomial(1, .45, n)
    tp53 = rng.binomial(1, .25 + .25 * idh, n)      # deliberate collinearity
    prolif = rng.normal(size=n) - .4 * idh
    genes = (CANONICAL + [g for g in METABOLIC if g != "C12orf5"]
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


def run_selftest_b(args, log):
    out = Path(args.outdir); out.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(11)
    log("TRACK B SELF TEST - synthetic data with planted truth")
    log("=" * 70)
    ids, idh, tp53, prolif, genes, X = _synth_cohort(out, rng)
    n = len(ids)

    log("\n--- REPLICATE on planted TRUE effect (expect PASS) ---")
    a = argparse.Namespace(expression=out / "synth_expression.tsv",
                           mutations=out / "synth_mutations.tsv",
                           clinical=out / "synth_clinical.tsv",
                           cohort_name="SYNTHETIC_REPLICATION",
                           outdir=out / "replicate")
    run_part1(a, log)

    A = pd.DataFrame(rng.normal(size=(200, n)),
                     index=[f"H3-K{i}k" for i in range(100)]
                     + [f"GENE{i}-K{i}k" for i in range(100)],
                     columns=ids).add(-0.7 * idh, axis=1)
    A.insert(0, "site", A.index)
    A.to_csv(out / "synth_acetylome.tsv", sep="\t", index=False)
    log("\n--- MEDIATION on measured acetylation ---")
    log("    (planted truth: IDH acts on acetylation and on p53 output as two")
    log("     PARALLEL effects, with no causal link. Any apparent mediation")
    log("     here is the known limitation, not a real mediated path.)")
    am = argparse.Namespace(expression=out / "synth_expression.tsv",
                            mutations=out / "synth_mutations.tsv",
                            acetylome=out / "synth_acetylome.tsv",
                            outdir=out / "mediation")
    run_mediation(am, log)

    rng2 = np.random.default_rng(555)      # own seed: block is reproducible
    m = 500; lids = [f"ACH-{i:06d}" for i in range(m)]
    G = pd.DataFrame(rng2.normal(size=(len(genes), m)), index=genes, columns=lids)
    tp53l = rng2.binomial(1, .5, m)
    for g in CANONICAL:
        G.loc[g] += -1.0 * tp53l
    canl = G.loc[CANONICAL].apply(lambda r: (r - r.mean()) / r.std(), axis=1).mean()
    Go = G.copy(); Go.insert(0, "gene", Go.index)
    Go.to_csv(out / "synth_ccle_expr.tsv", sep="\t", index=False)
    pd.DataFrame({"ModelID": lids, "TP53": tp53l}
                 ).to_csv(out / "synth_ccle_mut.tsv", sep="\t", index=False)
    drug = pd.DataFrame({"ModelID": lids})
    for d in ["vorinostat", "panobinostat", "entinostat"]:
        drug[d] = 0.5 * canl.values + rng2.normal(0, .5, m)
    for d in ["cisplatin", "paclitaxel", "gemcitabine"]:
        drug[d] = rng2.normal(0, .5, m)
    drug.to_csv(out / "synth_drug.tsv", sep="\t", index=False)
    pd.DataFrame({"ModelID": lids,
                  "OncotreeLineage": rng2.choice(
                      ["Lung", "Skin", "Breast", "CNS/Brain"], m)}
                 ).to_csv(out / "synth_info.tsv", sep="\t", index=False)
    log("\n--- PART 2 on planted TRUE drug effect (expect PASS) ---")
    a2 = argparse.Namespace(expression=out / "synth_ccle_expr.tsv",
                            mutations=out / "synth_ccle_mut.tsv",
                            drug=out / "synth_drug.tsv",
                            sample_info=out / "synth_info.tsv",
                            drug_metric="auc", outdir=out / "part2")
    run_part2(a2, log)

    rng3 = np.random.default_rng(777)      # own seed: block is reproducible
    k = 32; sids = [f"S{i:02d}" for i in range(k)]
    treated = np.array([0, 1] * (k // 2))
    Gp = pd.DataFrame(rng3.normal(size=(len(genes), k)), index=genes, columns=sids)
    for g in CANONICAL:
        Gp.loc[g] += 1.0 * treated
    Gp.insert(0, "gene", Gp.index)
    Gp.to_csv(out / "synth_perturb_expression.tsv", sep="\t", index=False)
    pd.DataFrame({"sample": sids,
                  "group": np.where(treated == 1, "IDHi", "vehicle")}
                 ).to_csv(out / "synth_perturb_design.tsv", sep="\t", index=False)
    log("\n--- PART 3 on planted TRUE effect (expect PASS) ---")
    a3 = argparse.Namespace(expression=out / "synth_perturb_expression.tsv",
                            design=out / "synth_perturb_design.tsv",
                            reference_group="vehicle", outdir=out / "part3")
    run_part3(a3, log)

    log("\n" + "=" * 70)
    log("TRACK B SELF TEST COMPLETE. Confirm above:")
    log("  replicate -> VERDICT: PASS")
    log("  part2     -> VERDICT: PASS")
    log("  part3     -> VERDICT: PASS")
    log("If any of those is wrong, do not run on real data.")
    return 0


def run_mediation(args, log):
    """Part 1b TEST 3 - mediation through MEASURED acetylation (CPTAC only)."""
    log("MEDIATION - does measured acetylation carry the IDH effect?")
    log("=" * 70)
    log("Route A says IDH acts on canonical p53 output THROUGH acetylation.")
    log("You hold the only data that can test this with acetylation actually")
    log("measured rather than inferred.")
    log("")
    expr = load_expression(args.expression, log)
    muts = load_mutation_status(args.mutations, log)
    scores, meta = build_scores(expr, log)
    scores.index = normalise_ids(scores.index)
    scores = scores[~scores.index.duplicated()]
    df = scores.join(muts, how="inner")
    df["IDH_mut"] = (df["IDH1"] | df["IDH2"]).astype(int)
    wt = df[df["TP53"] == False].copy()
    log(f"  TP53-wild-type tumours: n = {len(wt)}")
    log(f"  of which IDH-mutant: {int(wt.IDH_mut.sum())}")
    if int(wt.IDH_mut.sum()) < 8:
        log("  WARNING: very few IDH-mutant cases. CPTAC GBM is IDH-poor by")
        log("  construction. Report the count; this may be uninterpretable.")

    ac = load_feature_matrix(args.acetylome, log, wt.index, "acetylome")
    hist = [s for s in ac.index
            if re.match(r"^(H1|H2A|H2B|H3|H4|HIST)", str(s), re.I)]
    log(f"  acetylation sites: {ac.shape[0]} total, {len(hist)} histone")
    common = wt.index.intersection(ac.columns)
    log(f"  tumours with both: n = {len(common)}")
    if len(common) < 40:
        log("FATAL: fewer than 40 tumours overlap.")
        return 2
    wt.loc[common, "acetyl_global"] = ac[common].median(axis=0)
    if hist:
        wt.loc[common, "acetyl_histone"] = ac.loc[hist, common].median(axis=0)

    log("")
    log("TP53 SITE CHECK - is p53's own acetylation measured here at all?")
    tp53_sites = [s for s in ac.index
                  if re.match(r"^(TP53|P53)[-_:]", str(s), re.I)]
    log(f"  TP53 acetyl-lysine sites found: {len(tp53_sites)}")
    if tp53_sites:
        log(f"  {tp53_sites}")
        log("  If these are real this is a DIRECT measurement and it changes")
        log("  the whole project. Tell your partner today.")
    else:
        log("  none, as expected. Every acetylation claim stays an inference.")

    out_rows = []
    for med in ["acetyl_global", "acetyl_histone"]:
        if med in wt.columns:
            r = _mediation(wt.loc[common], "IDH_mut", med, "canonical",
                           ["proliferation"], log, f"IDH -> {med} -> canonical")
            if r:
                out_rows.append(r)
    out = Path(args.outdir); out.mkdir(parents=True, exist_ok=True)
    if out_rows:
        pd.DataFrame(out_rows).to_csv(out / "mediation_results.csv", index=False)
    json.dump({"n_overlap": int(len(common)),
               "n_IDHmut": int(wt.IDH_mut.sum()),
               "tp53_sites_found": tp53_sites, "mediation": out_rows},
              open(out / "mediation_gate.json", "w"), indent=2, default=str)
    log(f"\nwritten to {out.resolve()}/")
    return 0


def main():
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="part", required=True)

    sr = sub.add_parser("replicate", help="Part 1 re-run in CPTAC - RUN THIS BLIND")
    sr.add_argument("--expression", required=True)
    sr.add_argument("--mutations", required=True)
    sr.add_argument("--clinical")
    sr.add_argument("--cohort-name", default="CPTAC_GBM")
    sr.add_argument("--outdir", default="results/replicate")

    sm = sub.add_parser("mediation", help="measured-acetylation mediation")
    sm.add_argument("--expression", required=True)
    sm.add_argument("--mutations", required=True)
    sm.add_argument("--acetylome", required=True)
    sm.add_argument("--outdir", default="results/mediation")

    s2 = sub.add_parser("part2", help="HDAC-inhibitor sensitivity test")
    s2.add_argument("--expression", required=True)
    s2.add_argument("--mutations", required=True)
    s2.add_argument("--drug", required=True)
    s2.add_argument("--sample-info")
    s2.add_argument("--drug-metric", default="auc",
                    choices=["auc", "ic50", "ec50", "viability", "zscore"])
    s2.add_argument("--outdir", default="results/part2")

    s3 = sub.add_parser("part3", help="IDH perturbation test")
    s3.add_argument("--expression", required=True)
    s3.add_argument("--design", required=True)
    s3.add_argument("--reference-group", default="")
    s3.add_argument("--outdir", default="results/part3")

    st = sub.add_parser("selftest", help="synthetic data, no downloads")
    st.add_argument("--outdir", default="selftest_out")

    args = p.parse_args()
    log = Log()
    print_contract(log, "TRACK B - Measured acetylation and model systems")
    fn = {"replicate": run_part1, "mediation": run_mediation,
          "part2": run_part2, "part3": run_part3,
          "selftest": run_selftest_b}[args.part]
    try:
        code = fn(args, log)
    finally:
        Path(args.outdir).mkdir(parents=True, exist_ok=True)
        log.save(Path(args.outdir) / f"trackB_{args.part}_log.txt")
    return code



if __name__ == "__main__":
    sys.exit(main())
