#!/usr/bin/env python3
"""
Why do the two matrices disagree about SLC7A11?

THE PROBLEM
-----------
In TCGA.GBMLGG.sampleMap_HiSeqV2, adjusted for age, sex, grade, proliferation
and neuronal content, SLC7A11 is 0.957 standard deviations LOWER in IDH-mutant
TP53-wild-type glioma (p = 3.6e-08).

In the Xena TOIL recompute, the same patients show NO difference at all:
IDH-mutant +0.425 and IDH-wild-type +0.426 relative to GTEx normal brain.

Only two things can produce that, and they have opposite consequences:

  (1) THE COVARIATES. The TCGA number is adjusted and the TOIL one is not.
      If the raw difference is also near zero in HiSeqV2, then -0.957 is a
      conditional effect created by adjusting for grade and proliferation,
      and it must be reported as such rather than as "SLC7A11 is lower".

  (2) THE PIPELINE. TOIL reprocesses from raw reads with its own annotation,
      and the two quantifications can disagree gene by gene. If the raw
      difference is large in HiSeqV2 and absent in TOIL for the SAME tumours,
      then the result is an artefact of one pipeline and cannot be reported
      from a single matrix at all.

WHAT THIS RUNS
--------------
For the identical set of TP53-wild-type patients, in BOTH matrices:
  * the unadjusted IDH-mutant minus IDH-wild-type difference
  * the same difference adjusted exactly as the contract specifies
  * the per-patient correlation between the two pipelines' values

The correlation is the decisive number. Two quantifications of one gene in one
tumour should agree closely. If they do not, neither matrix can be trusted
about this gene on its own.

USAGE
-----
  python3 slc7a11_pipeline_check.py \\
      --expression TCGA.GBMLGG.sampleMap_HiSeqV2 \\
      --genes      final_project_v2_for_Asma/gene_sets_v2.json \\
      --mutations  lgggbm_tcga_pub/data_mutations.txt \\
      --clinical   lgggbm_tcga_pub/data_clinical_patient.txt \\
      --samples    lgggbm_tcga_pub/data_clinical_sample.txt \\
      --outdir     results/pipeline_check
"""

from __future__ import annotations

import argparse
import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HOST = "https://toil.xenahubs.net"
EXPR_DS = "TcgaTargetGtex_RSEM_Hugo_norm_count"


class Log:
    def __init__(self):
        self.lines = []

    def __call__(self, m=""):
        print(m, flush=True)
        self.lines.append(str(m))

    def save(self, p):
        Path(p).write_text("\n".join(self.lines) + "\n")


def stem(ids):
    out = []
    for s in ids:
        s = str(s).strip().replace(".", "-")
        m = re.match(r"^(TCGA-[A-Z0-9]{2}-[A-Z0-9]{4})", s, re.I)
        out.append(m.group(1).upper() if m else str(s).upper())
    return out


def is_primary(ids):
    out = []
    for s in ids:
        s = str(s).strip().replace(".", "-")
        m = re.match(r"^TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}-(\d{2})", s, re.I)
        out.append(m is None or m.group(1) == "01")
    return out


def read_cbio(path):
    n = 0
    with open(path, errors="replace") as fh:
        for line in fh:
            if line.startswith("#"):
                n += 1
            else:
                break
    return pd.read_csv(path, sep="\t", skiprows=n, low_memory=False)


def zrows(df):
    return df.sub(df.mean(axis=1), axis=0).div(
        df.std(axis=1).replace(0, np.nan), axis=0)


def module(expr, genes, aliases):
    rows = []
    for g in genes:
        G = g.upper()
        hit = G if G in expr.index else next(
            (a.upper() for a in aliases.get(g, []) if a.upper() in expr.index), None)
        if hit:
            rows.append(hit)
    return zrows(expr.loc[rows]).mean(axis=0) if rows else None


def fit(d, outcome, covars, log, label):
    import statsmodels.api as sm
    cols = [outcome, "IDH"] + covars
    dd = d[[c for c in cols if c in d.columns]].dropna()
    if len(dd) < 30:
        log(f"    {label}: only {len(dd)} complete cases")
        return np.nan, np.nan, np.nan, len(dd)
    X = sm.add_constant(dd[["IDH"] + [c for c in covars
                                      if c in dd.columns]].astype(float))
    m = sm.OLS(dd[outcome].astype(float), X).fit(cov_type="HC3")
    b, se, p = float(m.params["IDH"]), float(m.bse["IDH"]), float(m.pvalues["IDH"])
    log(f"    {label:<34} {b:+.3f} [{b-1.96*se:+.3f}, {b+1.96*se:+.3f}]  "
        f"p = {p:<10.3g} n = {len(dd)}")
    return b, se, p, len(dd)


def main():
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--expression", required=True)
    ap.add_argument("--genes", required=True)
    ap.add_argument("--mutations", required=True)
    ap.add_argument("--clinical", required=True)
    ap.add_argument("--samples", required=True)
    ap.add_argument("--gene", default="SLC7A11")
    ap.add_argument("--outdir", default="results/pipeline_check")
    ap.add_argument("--host", default=HOST)
    ap.add_argument("--expr-dataset", default=EXPR_DS)
    ap.add_argument("--toil-local", help="skip the Xena query; a saved 2-col csv")
    args = ap.parse_args()

    out = Path(args.outdir)
    out.mkdir(parents=True, exist_ok=True)
    log = Log()
    G = args.gene.upper()
    log("=" * 72)
    log(f"  {G}: do the two quantifications agree?")
    log("  HiSeqV2 (TCGA pipeline) against the Xena TOIL recompute")
    log("=" * 72)
    log("")

    C = json.loads(Path(args.genes).read_text())
    aliases = C.get("gene_aliases", {})
    neu = list(C["sets"]["neuronal"]["genes"])
    pro = list(C["sets"]["proliferation"]["genes"])
    need = sorted({G, *[g.upper() for g in neu], *[g.upper() for g in pro],
                   *[a.upper() for v in aliases.values() for a in v]})

    # ---- HiSeqV2 -----------------------------------------------------
    log("HiSeqV2")
    H = pd.read_csv(args.expression, sep="\t", index_col=0, low_memory=False)
    keep = is_primary(H.columns)
    H = H.loc[:, keep]
    H.index = [str(i).strip().upper() for i in H.index]
    H.columns = stem(H.columns)
    H = H.loc[:, ~H.columns.duplicated()]
    H = H.apply(pd.to_numeric, errors="coerce")
    log(f"  {H.shape[0]} genes x {H.shape[1]} primary tumours")
    if G not in H.index:
        log(f"FATAL: {G} not in HiSeqV2")
        log.save(out / "pipeline_check_log.txt")
        return 2

    # ---- TOIL --------------------------------------------------------
    if args.toil_local:
        log(f"TOIL values from {args.toil_local}")
        T = pd.read_csv(args.toil_local, index_col=0)
        T.index = stem(T.index)
        T = T[~T.index.duplicated()]
        T.columns = [str(c).strip().upper() for c in T.columns]
        toil = T[G] if G in T.columns else T.iloc[:, 0]
        # modules: use saved columns if present, else rebuild from the genes
        def col_or_module(name, genes):
            if name.upper() in T.columns:
                return T[name.upper()]
            sub = T[[c for c in T.columns
                     if c in {g.upper() for g in genes}]]
            return zrows(sub.T).mean(axis=0) if sub.shape[1] else None
        toil_pro = col_or_module("proliferation", pro)
        toil_neu = col_or_module("neuronal", neu)
    else:
        import xenaPython as xena
        log(f"Querying {args.host} for {len(need)} genes")
        samples = xena.dataset_samples(args.host, args.expr_dataset, None)
        tcga = [s for s in samples if str(s).upper().startswith("TCGA")]
        log(f"  TCGA samples in the TOIL matrix: {len(tcga)}")
        vals = xena.dataset_fetch(args.host, args.expr_dataset, tcga, need)
        X = pd.DataFrame(vals, index=need, columns=tcga).astype(float)
        X = X.loc[:, is_primary(X.columns)]
        X.columns = stem(X.columns)
        X = X.loc[:, ~X.columns.duplicated()]
        toil = X.loc[G]
        toil_pro = module(X, pro, aliases)
        toil_neu = module(X, neu, aliases)
        X.T.to_csv(out / "toil_values.csv")
        log(f"  usable TOIL tumours: {X.shape[1]}")
    log("")

    # ---- groups ------------------------------------------------------
    maf = read_cbio(args.mutations)
    gcol = next(c for c in maf.columns if c.lower() in ("hugo_symbol", "gene"))
    scol = next(c for c in maf.columns if "tumor_sample" in c.lower())
    cls = next((c for c in maf.columns if c.lower() == "variant_classification"), None)
    if cls:
        silent = {"silent", "intron", "3'utr", "5'utr", "3'flank", "5'flank",
                  "rna", "igr", "lincrna"}
        maf = maf[~maf[cls].astype(str).str.lower().isin(silent)]
    maf["_p"] = stem(maf[scol])
    sequenced = set(maf["_p"])
    tp53 = set(maf.loc[maf[gcol].astype(str).str.upper() == "TP53", "_p"])

    smp = read_cbio(args.samples)
    smp.index = stem(smp["PATIENT_ID"])
    smp = smp[~smp.index.duplicated()]
    idh = smp["IDH_STATUS"].astype(str).str.strip().str.lower()
    pat = read_cbio(args.clinical)
    pat.index = stem(pat["PATIENT_ID"])
    pat = pat[~pat.index.duplicated()]

    d = pd.DataFrame(index=sorted(set(H.columns) & set(toil.index) & sequenced))
    d = d[~d.index.isin(tp53)]
    d["IDH"] = idh.reindex(d.index).map({"mutant": 1.0, "wt": 0.0})
    d = d[d.IDH.notna()]
    d["hiseq"] = H.loc[G].reindex(d.index)
    d["toil"] = toil.reindex(d.index)
    d["pro_h"] = module(H, pro, aliases).reindex(d.index)
    d["neu_h"] = module(H, neu, aliases).reindex(d.index)
    d["pro_t"] = (toil_pro.reindex(d.index) if toil_pro is not None else np.nan)
    d["neu_t"] = (toil_neu.reindex(d.index) if toil_neu is not None else np.nan)
    d["age"] = pd.to_numeric(pat.reindex(d.index).get("AGE"), errors="coerce")
    sex = pat.reindex(d.index).get("SEX")
    d["sex"] = (sex.astype(str).str.strip().str.lower() == "male").astype(float)
    gr = smp.reindex(d.index).get("GRADE")
    d["grade"] = pd.to_numeric(gr.astype(str).str.extract(r"G?(\d)")[0],
                               errors="coerce")

    log(f"PATIENTS IN BOTH MATRICES, TP53-wild-type, IDH known: {len(d)}")
    log(f"  IDH-mutant {int(d.IDH.sum())} | IDH-wild-type {int((d.IDH==0).sum())}")
    log("")

    # ---- the decisive number -------------------------------------------
    cc = d[["hiseq", "toil"]].dropna()
    r = float(np.corrcoef(cc.hiseq, cc.toil)[0, 1]) if len(cc) > 10 else np.nan
    rs = cc.corr(method="spearman").iloc[0, 1] if len(cc) > 10 else np.nan
    log("AGREEMENT BETWEEN THE TWO PIPELINES")
    log(f"  Pearson r  = {r:.3f}")
    log(f"  Spearman r = {rs:.3f}   (n = {len(cc)} tumours measured twice)")
    log("")
    if np.isfinite(r):
        if r > 0.85:
            log("  The two quantifications agree closely. The disagreement is")
            log("  therefore NOT the pipeline - look at the covariates below.")
        elif r > 0.5:
            log("  Moderate agreement only. Some of the disagreement is the")
            log("  pipeline. Treat a single-matrix result for this gene as")
            log("  provisional.")
        else:
            log("  THE TWO PIPELINES DO NOT AGREE about this gene in the same")
            log("  tumours. No result about it from one matrix alone can be")
            log("  reported. This is the explanation, and it is a problem.")
    log("")

    # ---- unadjusted vs adjusted, in each matrix -------------------------
    log("IDH-MUTANT MINUS IDH-WILD-TYPE, SAME PATIENTS")
    log("  (z-scored within each matrix so the two are on one scale)")
    for col, pc, nc, name in (("hiseq", "pro_h", "neu_h", "HiSeqV2"),
                              ("toil", "pro_t", "neu_t", "TOIL")):
        z = (d[col] - d[col].mean()) / d[col].std()
        dd = d.assign(**{f"z_{col}": z})
        log(f"  {name}")
        rows = []
        rows.append(("unadjusted",) + fit(dd, f"z_{col}", [], log, "unadjusted"))
        covs = [c for c in [pc, nc, "age", "sex", "grade"] if dd[c].notna().any()]
        rows.append(("adjusted",) + fit(dd, f"z_{col}", covs, log,
                                        "adjusted (contract covariates)"))
        log("")

    # ---- verdict ---------------------------------------------------------
    zh = (d.hiseq - d.hiseq.mean()) / d.hiseq.std()
    zt = (d.toil - d.toil.mean()) / d.toil.std()
    dh = dh_ = None
    try:
        dh = float(zh[d.IDH == 1].mean() - zh[d.IDH == 0].mean())
        dt = float(zt[d.IDH == 1].mean() - zt[d.IDH == 0].mean())
    except Exception:
        dh = dt = np.nan
    log("=" * 72)
    log("VERDICT")
    log("=" * 72)
    log(f"  raw IDH difference, HiSeqV2 : {dh:+.3f} SD")
    log(f"  raw IDH difference, TOIL    : {dt:+.3f} SD")
    log("")
    if np.isfinite(dh) and np.isfinite(dt):
        if abs(dh - dt) < 0.25:
            log("  The two matrices agree on the RAW difference. Whatever")
            log("  produced -0.957 in the main analysis is therefore the")
            log("  COVARIATE ADJUSTMENT, not the pipeline. Report the gene's")
            log("  effect as conditional on grade and proliferation, and give")
            log("  the unadjusted number beside it.")
        else:
            log("  The two matrices DISAGREE on the raw difference for the same")
            log("  tumours. This is a quantification problem, not biology.")
            log("  Any claim about this gene needs both matrices reported, or")
            log("  needs to be withdrawn until a third source settles it.")
            log("")
            log("  This matters more than it looks: the contract's selectivity")
            log("  result depends entirely on this gene's sign flip, so a")
            log("  pipeline-specific value puts that result in question too.")
    log("=" * 72)

    d.to_csv(out / f"{G}_pipeline_check.csv")
    log("")
    log(f"per-tumour values: {(out / f'{G}_pipeline_check.csv').resolve()}")

    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig, ax = plt.subplots(figsize=(6.2, 5.6))
        for v, c, lab in ((1, "#257de0", "IDH-mutant"), (0, "#f47230", "IDH-wild-type")):
            s = d[d.IDH == v]
            ax.scatter(s.hiseq, s.toil, s=26, c=c, alpha=0.7,
                       edgecolors="white", lw=0.5, label=lab)
        ax.set_xlabel(f"{G}, HiSeqV2 (log2)", fontsize=10)
        ax.set_ylabel(f"{G}, TOIL recompute (log2)", fontsize=10)
        ax.set_title(f"One gene, one tumour, two pipelines  (r = {r:.2f})",
                     fontsize=12.5, fontweight="bold", loc="left", color="#191919")
        ax.legend(frameon=False, fontsize=9)
        for s_ in ("top", "right"):
            ax.spines[s_].set_visible(False)
        ax.grid(color="#d8d8d8", lw=0.8)
        ax.set_axisbelow(True)
        fig.tight_layout()
        fig.savefig(out / f"{G}_pipeline_check.png", dpi=200)
        plt.close(fig)
        log(f"figure: {(out / f'{G}_pipeline_check.png').resolve()}")
    except Exception as ex:
        log(f"(figure skipped: {ex})")

    log.save(out / "pipeline_check_log.txt")
    print(f"\nWritten to {out.resolve()}/")
    return 0


if __name__ == "__main__":
    sys.exit(main())
