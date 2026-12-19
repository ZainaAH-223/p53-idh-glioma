#!/usr/bin/env python3
"""
STEP 1 - CCLE premise test (neuron-free)
=========================================

Question
--------
Does the abundance of acetyl-CoA-related metabolites predict histone acetylation
across ~900 cancer cell lines?

Why this comes first
--------------------
Histones are an enormous acetyl sink relative to p53, which is low-abundance and
short-lived. If acetyl supply does not move histone acetylation here - with no
neurons, no tumour purity, no deconvolution and ~10x the sample size of CPTAC -
it will not move p53 in tumour tissue. A null closes the arm cheaply.

Pre-specified gate (decide BEFORE looking at output)
----------------------------------------------------
  GATE A PASSES if ALL of:
    (A1) >= 1 acetyl-CoA-axis metabolite associates with >= 1 histone acetyl
         mark at BH q < 0.05, with one BH correction spanning every test run
         (acetyl marks AND methyl control marks together).
    (A2) The sign of the composite acetyl-supply score's effect is consistent
         across the significant acetyl marks (>= 70% same direction).
    (A3) Specificity: |effect| is larger for acetyl marks than for
         methylation-only marks (one-sided Mann-Whitney, p < 0.05).
         Acetyl supply should move acetylation, not methylation. If both move
         equally, the signal is a generic cell-state axis, not acetyl supply.

  A1 fails          -> premise dead. Stop. Report the null.
  A1 passes, A3 fails -> signal is confounded by global cell state. Proceed only
                       with lineage and growth-rate covariates, and say so.
  All pass          -> proceed to Step 2 (CPTAC).

Inputs (download once from https://depmap.org/portal/data_page/)
----------------------------------------------------------------
  --metabolomics   CCLE metabolomics, 225 metabolites x ~928 lines
                   (Li et al. 2019 Nat Med; file is usually named like
                    CCLE_metabolomics_20190502.csv)
  --chromatin      CCLE Global Chromatin Profiling, ~42 histone marks
                   (file is usually named like
                    CCLE_GlobalChromatinProfiling_20181130.csv)
  --sample-info    optional; adds lineage and, if present, growth rate

The script does not hardcode column names or release filenames. It detects the
ID column, matches metabolites by name, and classifies marks by their names.

Usage
-----
  python3 step1_ccle_premise.py --metabolomics MET.csv --chromatin GCP.csv \
      [--sample-info sample_info.csv] [--covariates lineage] --outdir results/

  python3 step1_ccle_premise.py --synthetic --outdir dryrun/     # code check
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
from statsmodels.stats.multitest import multipletests
import statsmodels.api as sm


# ----------------------------------------------------------------------------
# The acetyl-CoA axis, pre-specified.
# Matched case-insensitively as substrings against metabolite column names,
# because CCLE's naming varies between releases.
# ----------------------------------------------------------------------------
ACETYL_AXIS = {
    "citrate":          ["citrate", "citric"],   # ACLY substrate -> cytosolic acetyl-CoA
    "isocitrate":       ["isocitrate"],          # IDH1 substrate; the shared-node test
    "acetylcarnitine":  ["acetylcarnitine", "c2 carnitine", "acetyl-carnitine"],
    "acetate":          ["acetate", "acetic"],   # ACSS2 substrate; often absent
    "carnitine":        ["carnitine"],           # free carnitine, denominator
    "aspartate":        ["aspartate", "aspartic"],
}
# Specificity partner: these should NOT look like the acetyl axis.
NEGATIVE_METABOLITES = {
    "lactate":    ["lactate", "lactic"],
    "glutamine":  ["glutamine"],
}
# The composite score is built from these keys only.
COMPOSITE_KEYS = ["citrate", "isocitrate", "acetate"]


def detect_id_column(df: pd.DataFrame) -> str:
    """Find the cell-line identifier column without assuming a release's naming."""
    preferred = ["DepMap_ID", "ModelID", "depmap_id", "DepMapID", "CCLE_ID",
                 "CCLE Name", "CCLEName", "cell_line_display_name"]
    for c in preferred:
        if c in df.columns:
            return c
    # ACH-###### values anywhere?
    for c in df.columns:
        vals = df[c].astype(str).head(50)
        if vals.str.match(r"ACH-\d{6}").mean() > 0.5:
            return c
    # fall back to the first non-numeric column
    for c in df.columns:
        if not pd.api.types.is_numeric_dtype(df[c]):
            return c
    raise SystemExit("Could not find an identifier column. Pass a tidier file.")


def numeric_block(df: pd.DataFrame, id_col: str) -> pd.DataFrame:
    """Index by ID, keep numeric feature columns only."""
    out = df.copy()
    out[id_col] = out[id_col].astype(str).str.strip()
    out = out.drop_duplicates(subset=[id_col]).set_index(id_col)
    out = out.select_dtypes(include=[np.number])
    out = out.loc[:, out.notna().sum() >= 20]          # drop near-empty features
    return out


def match_metabolites(columns, spec: dict) -> dict:
    """Map a logical metabolite name -> the actual column, by substring."""
    found = {}
    low = {c: c.lower() for c in columns}
    for key, patterns in spec.items():
        hits = [c for c, lc in low.items() if any(p in lc for p in patterns)]
        if hits:
            # shortest name = least decorated (e.g. "citrate" over "isocitrate-x")
            found[key] = sorted(hits, key=len)[0]
    return found


def classify_marks(columns) -> tuple[list, list, list]:
    """Split histone proteoforms into acetylated, explicitly-unacetylated, methyl-only.

    CRITICAL: CCLE GCP names proteoforms with an occupancy digit - 'H3K9ac1K14ac0'
    carries acetyl at K9 and NO acetyl at K14, while 'H3K9me0K14ac0' carries
    neither. Matching a bare 'ac' would score unacetylated proteoforms as
    acetylated and destroy the contrast. Acetyl therefore requires ac[1-9].

    The ac0 family is a directional control: if acetyl supply rises, the
    UNacetylated proteoform of the same peptide should fall.
    """
    acetyl, unacetylated, methyl_only = [], [], []
    for c in columns:
        lc = c.lower()
        has_ac_pos = bool(re.search(r"ac[1-9]", lc))
        has_ac_zero = bool(re.search(r"ac0", lc))
        has_me_pos = bool(re.search(r"me[1-9]", lc))
        if has_ac_pos:
            acetyl.append(c)
        elif has_ac_zero:
            unacetylated.append(c)
        elif has_me_pos:
            methyl_only.append(c)
    return acetyl, unacetylated, methyl_only


def zscore(s: pd.Series) -> pd.Series:
    sd = s.std(ddof=0)
    return (s - s.mean()) / sd if sd and np.isfinite(sd) and sd > 0 else s * 0.0


def fit_one(y: pd.Series, x: pd.Series, covars: pd.DataFrame | None):
    """OLS of one mark on one predictor, HC3 robust SE. Returns dict or None."""
    frame = pd.concat([y.rename("y"), x.rename("x")], axis=1)
    if covars is not None and len(covars.columns):
        frame = frame.join(covars, how="left")
    frame = frame.dropna()
    if len(frame) < 30:
        return None
    X = sm.add_constant(frame.drop(columns=["y"]), has_constant="add")
    try:
        res = sm.OLS(frame["y"], X).fit(cov_type="HC3")
    except Exception:
        return None
    if "x" not in res.params.index:
        return None
    rho, _ = stats.spearmanr(frame["x"], frame["y"])
    return {
        "n": int(len(frame)),
        "beta": float(res.params["x"]),
        "se": float(res.bse["x"]),
        "p": float(res.pvalues["x"]),
        "spearman_rho": float(rho),
    }


def make_synthetic(n=900, seed=7):
    """Synthetic data with a KNOWN planted effect, to verify the code path.

    Planted truth: a latent acetyl-supply factor drives citrate, acetate and
    acetylcarnitine, and drives acetyl marks (beta ~ 0.45) but NOT methyl marks.
    A correct pipeline must pass A1-A3 here.
    """
    rng = np.random.default_rng(seed)
    ids = [f"ACH-{i:06d}" for i in range(n)]
    supply = rng.normal(size=n)
    lineage = rng.choice(["lung", "skin", "blood", "breast", "colon"], n)
    lin_eff = pd.Series(lineage).map(
        {"lung": 0.0, "skin": 0.3, "blood": -0.4, "breast": 0.1, "colon": -0.1}
    ).to_numpy()

    met = pd.DataFrame({"DepMap_ID": ids})
    met["citrate"] = 0.8 * supply + rng.normal(scale=0.6, size=n)
    met["acetate"] = 0.6 * supply + rng.normal(scale=0.8, size=n)
    met["acetylcarnitine"] = 0.7 * supply + rng.normal(scale=0.7, size=n)
    met["carnitine"] = rng.normal(size=n)
    met["aspartate"] = 0.2 * supply + rng.normal(size=n)
    met["lactate"] = rng.normal(size=n)
    met["glutamine"] = rng.normal(size=n)
    for j in range(40):                                   # filler metabolites
        met[f"metabolite_{j}"] = rng.normal(size=n)

    gcp = pd.DataFrame({"DepMap_ID": ids})
    # CCLE GCP proteoform naming, with its occupancy digits
    for m in ["H3K9ac1K14ac0", "H3K9ac1K14ac1", "H3K18ac1K23ac0",
              "H3K18ac1K23ac1", "H3K27ac1K36me0", "H3K27ac1K36me1",
              "H3K4ac1", "H3K9me1K14ac1"]:
        gcp[m] = 0.45 * supply + 0.5 * lin_eff + rng.normal(scale=0.9, size=n)
    for m in ["H3K9me0K14ac0", "H3K18ac0K23ac0"]:        # ac0 control family
        gcp[m] = -0.40 * supply + 0.5 * lin_eff + rng.normal(scale=0.9, size=n)
    for m in ["H3K4me1", "H3K4me3", "H3K4me2",
              "H3K27me3K36me0", "H3K27me2K36me1", "H3K79me2", "H3K56me1"]:
        gcp[m] = 0.5 * lin_eff + rng.normal(scale=1.0, size=n)

    info = pd.DataFrame({"DepMap_ID": ids, "lineage": lineage})
    # knock out ~15% at random in each table, as real releases are ragged
    gcp.loc[rng.choice(n, int(0.15 * n), replace=False), gcp.columns[1:]] = np.nan
    return met, gcp, info


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--metabolomics")
    ap.add_argument("--chromatin")
    ap.add_argument("--sample-info")
    ap.add_argument("--covariates", default="",
                    help="comma-separated sample_info columns, e.g. lineage")
    ap.add_argument("--outdir", default="step1_results")
    ap.add_argument("--synthetic", action="store_true",
                    help="run on planted-truth synthetic data to verify the code")
    args = ap.parse_args()

    out = Path(args.outdir)
    out.mkdir(parents=True, exist_ok=True)
    log = []

    def say(msg):
        print(msg)
        log.append(msg)

    # ---------------- load ----------------
    if args.synthetic:
        say("MODE: synthetic dry run (planted truth; NOT a biological result)")
        met_raw, gcp_raw, info_raw = make_synthetic()
    else:
        if not (args.metabolomics and args.chromatin):
            ap.error("--metabolomics and --chromatin are required (or use --synthetic)")
        met_raw = pd.read_csv(args.metabolomics)
        gcp_raw = pd.read_csv(args.chromatin)
        info_raw = pd.read_csv(args.sample_info) if args.sample_info else None

    met_id, gcp_id = detect_id_column(met_raw), detect_id_column(gcp_raw)
    say(f"metabolomics: {met_raw.shape[0]} rows, id column '{met_id}'")
    say(f"chromatin:    {gcp_raw.shape[0]} rows, id column '{gcp_id}'")

    met = numeric_block(met_raw, met_id)
    gcp = numeric_block(gcp_raw, gcp_id)

    shared = met.index.intersection(gcp.index)
    say(f"cell lines with BOTH metabolome and chromatin profile: n = {len(shared)}")
    if len(shared) < 50:
        say("FATAL: fewer than 50 shared lines. The two files are probably keyed "
            "on different identifiers - map CCLE_ID to DepMap_ID via sample_info "
            "and rerun.")
        (out / "step1_log.txt").write_text("\n".join(log))
        return 2
    met, gcp = met.loc[shared], gcp.loc[shared]

    # ---------------- features ----------------
    axis = match_metabolites(met.columns, ACETYL_AXIS)
    negs = match_metabolites(met.columns, NEGATIVE_METABOLITES)
    say(f"acetyl-CoA axis metabolites matched: {axis if axis else 'NONE'}")
    say(f"negative-control metabolites matched: {negs if negs else 'NONE'}")
    if not any(k in axis for k in COMPOSITE_KEYS):
        say("FATAL: none of citrate / acetate / acetylcarnitine found. Inspect the "
            "metabolite column names and extend ACETYL_AXIS.")
        (out / "step1_log.txt").write_text("\n".join(log))
        return 2

    acetyl_marks, unac_marks, methyl_marks = classify_marks(gcp.columns)
    say(f"histone proteoforms - acetylated (ac1+): {len(acetyl_marks)} | "
        f"explicitly unacetylated (ac0): {len(unac_marks)} | "
        f"methylation-only control: {len(methyl_marks)}")
    if not acetyl_marks:
        say("FATAL: no acetyl marks detected in the chromatin table.")
        (out / "step1_log.txt").write_text("\n".join(log))
        return 2

    # composite acetyl-supply score = mean z of the three supply metabolites
    comp_cols = [axis[k] for k in COMPOSITE_KEYS if k in axis]
    composite = pd.concat([zscore(met[c]) for c in comp_cols], axis=1).mean(axis=1)
    composite.name = "acetyl_supply_score"
    say(f"composite acetyl-supply score built from: {comp_cols}")

    predictors = {"acetyl_supply_score": composite}
    for k, c in {**axis, **negs}.items():
        predictors[k] = zscore(met[c])

    # Acetyl LOADING of the carnitine pool. Raw acetylcarnitine tracks free
    # carnitine availability, so on log-scale data the difference of z-scores is
    # the log ratio - the standard acetyl-loading readout.
    if "acetylcarnitine" in axis and "carnitine" in axis:
        predictors["acetylcarnitine_ratio"] = zscore(
            zscore(met[axis["acetylcarnitine"]]) - zscore(met[axis["carnitine"]]))
        say("added derived predictor: acetylcarnitine / carnitine (log ratio)")

    # covariates
    covars = None
    if args.covariates and (info_raw is not None):
        info_id = detect_id_column(info_raw)
        info = info_raw.drop_duplicates(subset=[info_id]).set_index(
            info_raw[info_id].astype(str).str.strip().name
            if False else info_id)
        info.index = info.index.astype(str).str.strip()
        wanted = [c.strip() for c in args.covariates.split(",") if c.strip()]
        present = [c for c in wanted if c in info.columns]
        if present:
            cv = info.reindex(shared)[present]
            cv = pd.get_dummies(cv, drop_first=True, dtype=float)
            cv = cv.loc[:, cv.sum() >= 10]            # drop tiny lineages
            covars = cv
            say(f"covariates: {present} -> {cv.shape[1]} dummy columns")
        else:
            say(f"WARNING: requested covariates {wanted} not in sample info; "
                "running unadjusted")

    # ---------------- the tests, ONE BH correction over all of them ------------
    rows = []
    for pname, pvec in predictors.items():
        for mark in acetyl_marks + unac_marks + methyl_marks:
            r = fit_one(zscore(gcp[mark]), pvec, covars)
            if r is None:
                continue
            fam = ("acetyl" if mark in acetyl_marks else
                   "unacetylated" if mark in unac_marks else "methyl")
            r.update(predictor=pname, mark=mark, mark_family=fam,
                     predictor_family=("axis" if pname in list(axis) + ["acetyl_supply_score", "acetylcarnitine_ratio"]
                                       else "negative_control"))
            rows.append(r)

    res = pd.DataFrame(rows)
    if res.empty:
        say("FATAL: no model converged.")
        (out / "step1_log.txt").write_text("\n".join(log))
        return 2
    res["q"] = multipletests(res["p"], method="fdr_bh")[1]
    res = res.sort_values("q")
    res.to_csv(out / "step1_results.csv", index=False)
    say(f"{len(res)} tests run, one BH correction across all of them")

    # ---------------- the pre-specified gate ----------------
    axis_acetyl = res[(res.predictor_family == "axis") & (res.mark_family == "acetyl")]
    a1_hits = axis_acetyl[axis_acetyl.q < 0.05]
    A1 = len(a1_hits) > 0

    comp = res[(res.predictor == "acetyl_supply_score") &
               (res.mark_family == "acetyl") & (res.q < 0.05)]
    if len(comp):
        frac = max((comp.beta > 0).mean(), (comp.beta < 0).mean())
        A2 = bool(frac >= 0.70)
    else:
        frac, A2 = float("nan"), False

    comp_all = res[res.predictor == "acetyl_supply_score"]
    ac_abs = comp_all.loc[comp_all.mark_family == "acetyl", "beta"].abs()
    me_abs = comp_all.loc[comp_all.mark_family == "methyl", "beta"].abs()
    if len(ac_abs) >= 3 and len(me_abs) >= 3:
        u_p = float(stats.mannwhitneyu(ac_abs, me_abs, alternative="greater").pvalue)
        A3 = u_p < 0.05
    else:
        u_p, A3 = float("nan"), False

    verdict = ("PASS - proceed to Step 2 (CPTAC)" if (A1 and A2 and A3) else
               "FAIL - premise not supported; stop and report the null" if not A1 else
               "CONDITIONAL - signal present but specificity or consistency failed; "
               "rerun with lineage and growth-rate covariates before proceeding")

    say("")
    say("================ GATE A ================")
    say(f"A1  >=1 axis metabolite x acetyl mark at q<0.05 : {'PASS' if A1 else 'FAIL'} "
        f"({len(a1_hits)} hits)")
    say(f"A2  sign consistency of composite score >=70%   : {'PASS' if A2 else 'FAIL'} "
        f"(frac={frac:.2f})" if len(comp) else
        f"A2  sign consistency of composite score >=70%   : FAIL (no significant acetyl marks)")
    say(f"A3  acetyl |beta| > methyl |beta| (one-sided MW) : {'PASS' if A3 else 'FAIL'} "
        f"(p={u_p:.3g})")
    say(f"VERDICT: {verdict}")
    say("========================================")
    # Exploratory (NOT part of the pre-specified gate): the ac0 directional check.
    unac = res[(res.predictor == "acetyl_supply_score") &
               (res.mark_family == "unacetylated")]
    if len(unac):
        ac_mean = comp_all.loc[comp_all.mark_family == "acetyl", "beta"].mean()
        un_mean = unac.beta.mean()
        say("")
        say(f"[exploratory, not in the gate] mean beta on ACETYLATED proteoforms "
            f"{ac_mean:+.3f} vs on explicitly UNACETYLATED (ac0) proteoforms "
            f"{un_mean:+.3f}")
        say("  opposite signs = the supply score shifts occupancy toward acetylation "
            "within the same peptide, which is what the mechanism predicts")

    if len(a1_hits):
        say("")
        say("Top associations:")
        cols = ["predictor", "mark", "n", "beta", "spearman_rho", "p", "q"]
        say(a1_hits.head(10)[cols].to_string(index=False,
                                             float_format=lambda v: f"{v:.4g}"))

    (out / "gate_a.json").write_text(json.dumps({
        "mode": "synthetic" if args.synthetic else "real",
        "n_shared_lines": int(len(shared)),
        "n_tests": int(len(res)),
        "axis_metabolites": axis, "composite_from": comp_cols,
        "n_acetyl_marks": len(acetyl_marks), "n_methyl_marks": len(methyl_marks),
        "A1_any_hit": bool(A1), "A1_n_hits": int(len(a1_hits)),
        "A2_sign_consistency": None if np.isnan(frac) else round(float(frac), 3),
        "A2_pass": bool(A2),
        "A3_specificity_p": None if np.isnan(u_p) else u_p, "A3_pass": bool(A3),
        "verdict": verdict,
    }, indent=2))

    # ---------------- figures ----------------
    cp = comp_all.sort_values("beta")
    if len(cp):
        fig, ax = plt.subplots(figsize=(8, max(3.6, 0.3 * len(cp))))
        colors = ["#B4531A" if f == "acetyl" else "#8E9BA8" for f in cp.mark_family]
        ax.errorbar(cp.beta, range(len(cp)), xerr=1.96 * cp.se, fmt="none",
                    ecolor="#C9C2B4", lw=1.4, zorder=1)
        ax.scatter(cp.beta, range(len(cp)), c=colors, s=34, zorder=2)
        ax.axvline(0, color="#16202C", lw=1)
        ax.set_yticks(range(len(cp)))
        ax.set_yticklabels(cp.mark, fontsize=8)
        ax.set_xlabel("beta per SD of acetyl-supply score (95% CI)")
        ax.set_title("Gate A - composite acetyl supply vs histone marks\n"
                     "orange = acetylation, grey = methylation (control)", fontsize=10)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
        fig.tight_layout()
        fig.savefig(out / "gate_a_forest.png", dpi=170)
        plt.close(fig)

    if len(a1_hits):
        top = a1_hits.iloc[0]
        x, y = predictors[top.predictor], zscore(gcp[top["mark"]])
        d = pd.concat([x.rename("x"), y.rename("y")], axis=1).dropna()
        fig, ax = plt.subplots(figsize=(5.4, 4.6))
        ax.scatter(d.x, d.y, s=12, alpha=0.45, color="#1F6B6B",
                   edgecolors="none")
        b, a = np.polyfit(d.x, d.y, 1)
        xs = np.linspace(d.x.min(), d.x.max(), 50)
        ax.plot(xs, b * xs + a, color="#B4531A", lw=2)
        ax.set_xlabel(f"{top.predictor} (z)")
        ax.set_ylabel(f"{top['mark']} (z)")
        ax.set_title(f"Top hit: rho={top.spearman_rho:.2f}, q={top.q:.2g}, "
                     f"n={top.n}", fontsize=10)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
        fig.tight_layout()
        fig.savefig(out / "gate_a_top_hit.png", dpi=170)
        plt.close(fig)

    (out / "step1_log.txt").write_text("\n".join(log) + "\n")
    say(f"\nWritten to {out.resolve()}/ : step1_results.csv, gate_a.json, "
        "gate_a_forest.png, gate_a_top_hit.png, step1_log.txt")
    return 0 if A1 else 1


if __name__ == "__main__":
    sys.exit(main())
