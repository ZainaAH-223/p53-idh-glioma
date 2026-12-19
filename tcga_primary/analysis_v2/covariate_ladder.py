#!/usr/bin/env python3
"""
Which covariate is doing the work?

WHY
---
SLC7A11 shows NO raw difference between IDH-mutant and IDH-wild-type glioma
(-0.071, p = 0.50) but -0.895 once the contract's covariates are in the model,
and that pattern reproduces across two independent quantifications. So the
effect is a property of the MODEL, not of the tumours.

Grade and proliferation are consequences of IDH mutation, not confounders of
it: IDH-mutant tumours grow slowly and present at lower grade. Conditioning on
something that sits on the causal path can both remove a real effect and
manufacture one that does not exist marginally. This script shows exactly which
term is responsible, for every outcome in the contract.

WHAT IT FITS
------------
Two passes over canonical, metabolic, the contrast, and each contract gene:

  LADDER     covariates added cumulatively
               0  none
               1  + proliferation
               2  + neuronal
               3  + age, sex
               4  + grade            (= the contract model)

  LEAVE-ONE-OUT   the full model with each covariate removed in turn

The ladder shows where an effect appears or disappears. Leave-one-out names the
single term responsible. The covariate's own coefficient is printed too, because
the sign of that coefficient is what explains the direction of the distortion.

USAGE
-----
  python3 covariate_ladder.py \\
      --genes      final_project_v2_for_Asma/gene_sets_v2.json \\
      --expression TCGA.GBMLGG.sampleMap_HiSeqV2 \\
      --mutations  lgggbm_tcga_pub/data_mutations.txt \\
      --clinical   lgggbm_tcga_pub/data_clinical_patient.txt \\
      --samples    lgggbm_tcga_pub/data_clinical_sample.txt \\
      --outdir     results/ladder
"""

from __future__ import annotations

import argparse
import hashlib
import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd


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


def primary_mask(ids):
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


def resolve(expr, g, aliases):
    G = g.upper()
    if G in expr.index:
        return G
    for a in aliases.get(g, []):
        if a.upper() in expr.index:
            return a.upper()
    return None


def score(expr, genes_signed, aliases):
    rows, signs = [], []
    for g, s in genes_signed.items():
        hit = resolve(expr, g, aliases)
        if hit:
            rows.append(hit)
            signs.append(s)
    if not rows:
        return None
    z = zrows(expr.loc[rows])
    z = z.mul(pd.Series(signs, index=z.index), axis=0)
    return z.mean(axis=0)


def fit(d, outcome, covars):
    import statsmodels.api as sm
    cols = [outcome, "IDH"] + covars
    dd = d[[c for c in cols if c in d.columns]].dropna()
    if len(dd) < 30:
        return None
    X = sm.add_constant(dd[["IDH"] + covars].astype(float))
    m = sm.OLS(dd[outcome].astype(float), X).fit(cov_type="HC3")
    return dict(beta=float(m.params["IDH"]), se=float(m.bse["IDH"]),
                p=float(m.pvalues["IDH"]), n=int(len(dd)),
                coefs={c: float(m.params[c]) for c in covars})


def main():
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--genes", required=True)
    ap.add_argument("--expression", required=True)
    ap.add_argument("--mutations", required=True)
    ap.add_argument("--clinical", required=True)
    ap.add_argument("--samples", required=True)
    ap.add_argument("--outdir", default="results/ladder")
    args = ap.parse_args()

    out = Path(args.outdir)
    out.mkdir(parents=True, exist_ok=True)
    log = Log()

    C = json.loads(Path(args.genes).read_text())
    chash = hashlib.sha256(
        json.dumps(C, indent=2, sort_keys=True).encode()).hexdigest()[:12]
    aliases = C.get("gene_aliases", {})
    log("=" * 74)
    log("  COVARIATE LADDER - which term creates or destroys each effect?")
    log(f"  contract hash: {chash}")
    log("=" * 74)
    log("")

    # ---- data ---------------------------------------------------------
    H = pd.read_csv(args.expression, sep="\t", index_col=0, low_memory=False)
    H = H.loc[:, primary_mask(H.columns)]
    H.index = [str(i).strip().upper() for i in H.index]
    H.columns = stem(H.columns)
    H = H.loc[:, ~H.columns.duplicated()].apply(pd.to_numeric, errors="coerce")
    log(f"expression: {H.shape[0]} genes x {H.shape[1]} primary tumours")

    maf = read_cbio(args.mutations)
    gcol = next(c for c in maf.columns if c.lower() in ("hugo_symbol", "gene"))
    scol = next(c for c in maf.columns if "tumor_sample" in c.lower())
    cls = next((c for c in maf.columns if c.lower() == "variant_classification"), None)
    if cls:
        silent = {"silent", "intron", "3'utr", "5'utr", "3'flank", "5'flank",
                  "rna", "igr", "lincrna"}
        maf = maf[~maf[cls].astype(str).str.lower().isin(silent)]
    maf["_p"] = stem(maf[scol])
    sequenced, tp53 = set(maf["_p"]), set(
        maf.loc[maf[gcol].astype(str).str.upper() == "TP53", "_p"])

    smp = read_cbio(args.samples)
    smp.index = stem(smp["PATIENT_ID"])
    smp = smp[~smp.index.duplicated()]
    pat = read_cbio(args.clinical)
    pat.index = stem(pat["PATIENT_ID"])
    pat = pat[~pat.index.duplicated()]

    sets = C["sets"]
    d = pd.DataFrame(index=sorted(set(H.columns) & sequenced))
    d = d[~d.index.isin(tp53)]
    idh = smp["IDH_STATUS"].astype(str).str.strip().str.lower()
    d["IDH"] = idh.reindex(d.index).map({"mutant": 1.0, "wt": 0.0})
    d = d[d.IDH.notna()]

    for name in ("canonical", "metabolic", "proliferation", "neuronal"):
        s = score(H, sets[name]["genes"], aliases)
        d[name] = s.reindex(d.index)
    d["contrast"] = d["canonical"] - d["metabolic"]
    d["age"] = pd.to_numeric(pat.reindex(d.index).get("AGE"), errors="coerce")
    sex = pat.reindex(d.index).get("SEX")
    d["sex"] = (sex.astype(str).str.strip().str.lower() == "male").astype(float)
    gr = smp.reindex(d.index).get("GRADE")
    d["grade"] = pd.to_numeric(gr.astype(str).str.extract(r"G?(\d)")[0],
                               errors="coerce")

    genes = {}
    for sname in ("canonical", "metabolic"):
        for g in sets[sname]["genes"]:
            hit = resolve(H, g, aliases)
            if hit:
                z = zrows(H.loc[[hit]]).iloc[0]
                d[f"g_{g}"] = z.reindex(d.index)
                genes[g] = sname

    log(f"TP53-wild-type tumours: {len(d)}  "
        f"(IDH-mutant {int(d.IDH.sum())}, wild-type {int((d.IDH == 0).sum())})")
    log("")

    RUNGS = [("0 none", []),
             ("1 + proliferation", ["proliferation"]),
             ("2 + neuronal", ["proliferation", "neuronal"]),
             ("3 + age, sex", ["proliferation", "neuronal", "age", "sex"]),
             ("4 + grade  = CONTRACT", ["proliferation", "neuronal", "age",
                                        "sex", "grade"])]
    FULL = RUNGS[-1][1]

    rows = []

    # ---- modules ---------------------------------------------------------
    log("=" * 74)
    log("THE LADDER - covariates added cumulatively")
    log("=" * 74)
    for outcome in ("canonical", "metabolic", "contrast"):
        log(f"\n  {outcome.upper()}")
        for label, cv in RUNGS:
            r = fit(d, outcome, cv)
            if not r:
                continue
            flag = ""
            if r["p"] < 0.05:
                flag = "  *"
            log(f"    {label:<24} {r['beta']:+.3f} "
                f"[{r['beta']-1.96*r['se']:+.3f}, {r['beta']+1.96*r['se']:+.3f}]  "
                f"p = {r['p']:<10.3g} n = {r['n']}{flag}")
            rows.append(dict(pass_="ladder", outcome=outcome, model=label,
                             **{k: v for k, v in r.items() if k != "coefs"}))
    log("\n  * = p < 0.05")
    log("")

    # ---- leave one out ----------------------------------------------------
    log("=" * 74)
    log("LEAVE-ONE-OUT - the contract model with each covariate removed")
    log("  A large swing when one term is dropped names the term responsible.")
    log("=" * 74)
    for outcome in ("canonical", "metabolic", "contrast"):
        full = fit(d, outcome, FULL)
        if not full:
            continue
        log(f"\n  {outcome.upper()}   full model {full['beta']:+.3f}")
        for drop in FULL:
            cv = [c for c in FULL if c != drop]
            r = fit(d, outcome, cv)
            if not r:
                continue
            swing = r["beta"] - full["beta"]
            mark = "   <-- this term" if abs(swing) > 0.15 else ""
            log(f"    without {drop:<16} {r['beta']:+.3f}  "
                f"(change {swing:+.3f}){mark}")
            rows.append(dict(pass_="leave_one_out", outcome=outcome,
                             model=f"without {drop}",
                             **{k: v for k, v in r.items() if k != "coefs"}))
        log(f"    covariate coefficients in the full model:")
        for c, v in full["coefs"].items():
            log(f"       {c:<16} {v:+.3f}")
    log("")

    # ---- per gene, raw vs contract ----------------------------------------
    log("=" * 74)
    log("PER GENE - unadjusted against the contract model")
    log("  'created' = no raw effect but a large adjusted one.")
    log("  'hidden'  = a raw effect that adjustment removes.")
    log("=" * 74)
    log(f"  {'gene':<10} {'set':<10} {'unadjusted':>22} {'contract':>22}   verdict")
    for g, sname in genes.items():
        raw = fit(d, f"g_{g}", [])
        adj = fit(d, f"g_{g}", FULL)
        if not (raw and adj):
            continue
        verdict = ""
        if raw["p"] >= 0.05 and adj["p"] < 0.05 and abs(adj["beta"]) > 0.3:
            verdict = "CREATED by adjustment"
        elif raw["p"] < 0.05 and adj["p"] >= 0.05:
            verdict = "hidden by adjustment"
        elif raw["p"] < 0.05 and adj["p"] < 0.05:
            verdict = "robust"
        else:
            verdict = "absent either way"
        raw_s = f"{raw['beta']:+.3f} (p={raw['p']:.2g})"
        adj_s = f"{adj['beta']:+.3f} (p={adj['p']:.2g})"
        log(f"  {g:<10} {sname:<10} {raw_s:>22} {adj_s:>22}   {verdict}")
        rows.append(dict(pass_="per_gene", outcome=g, model="unadjusted",
                         **{k: v for k, v in raw.items() if k != "coefs"}))
        rows.append(dict(pass_="per_gene", outcome=g, model="contract",
                         **{k: v for k, v in adj.items() if k != "coefs"}))
    log("")

    res = pd.DataFrame(rows)
    res.to_csv(out / "covariate_ladder.csv", index=False)

    # ---- what it means -----------------------------------------------------
    lad = res[res.pass_ == "ladder"]
    log("=" * 74)
    log("READING IT")
    log("=" * 74)
    for outcome in ("canonical", "metabolic", "contrast"):
        s = lad[lad.outcome == outcome]
        if s.empty:
            continue
        b0 = float(s.iloc[0].beta)
        b4 = float(s.iloc[-1].beta)
        p0 = float(s.iloc[0].p)
        log(f"  {outcome:<10} raw {b0:+.3f} (p={p0:.2g})  ->  contract {b4:+.3f}")
        if p0 >= 0.05 and abs(b4) > 0.2:
            log(f"             this effect does NOT exist before adjustment.")
        elif abs(b4) > abs(b0) * 1.5:
            log(f"             adjustment roughly {abs(b4)/max(abs(b0),1e-9):.1f}x "
                f"the raw effect.")
        elif abs(b4) < abs(b0) * 0.6:
            log(f"             adjustment shrinks a real raw effect.")
        else:
            log(f"             broadly stable across the ladder.")
    log("")
    log("  Grade and proliferation are CONSEQUENCES of IDH mutation, not")
    log("  confounders of it. Conditioning on them answers 'among tumours of")
    log("  the same grade and growth rate' - a different question from 'what")
    log("  does IDH mutation do'. Whichever you report, say which one it is.")
    log("=" * 74)

    # ---- figure --------------------------------------------------------------
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig, ax = plt.subplots(figsize=(8.6, 4.8))
        cols = {"canonical": "#257de0", "metabolic": "#f47230",
                "contrast": "#00b894"}
        xs = range(len(RUNGS))
        for outcome, c in cols.items():
            s = lad[lad.outcome == outcome]
            if s.empty:
                continue
            ax.errorbar(list(xs)[:len(s)], s.beta, yerr=1.96 * s.se, fmt="o-",
                        color=c, lw=2, ms=8, capsize=3, label=outcome,
                        markeredgecolor="white", markeredgewidth=1.2)
        ax.axhline(0, color="#666666", lw=1.2)
        ax.set_xticks(list(xs))
        ax.set_xticklabels([r[0] for r in RUNGS], fontsize=9, rotation=12,
                           ha="right")
        ax.set_ylabel("IDH-mutant effect (z, 95% CI)", fontsize=10)
        ax.set_title("Where each effect comes from",
                     fontsize=13, fontweight="bold", loc="left", color="#191919")
        ax.legend(frameon=False, fontsize=9.5)
        for s_ in ("top", "right"):
            ax.spines[s_].set_visible(False)
        ax.grid(axis="y", color="#d8d8d8", lw=0.8)
        ax.set_axisbelow(True)
        fig.tight_layout()
        fig.savefig(out / "covariate_ladder.png", dpi=200)
        plt.close(fig)
        log(f"figure: {(out / 'covariate_ladder.png').resolve()}")
    except Exception as ex:
        log(f"(figure skipped: {ex})")

    log(f"results: {(out / 'covariate_ladder.csv').resolve()}")
    log.save(out / "covariate_ladder_log.txt")
    print(f"\nWritten to {out.resolve()}/")
    return 0


if __name__ == "__main__":
    sys.exit(main())
