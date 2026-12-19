#!/usr/bin/env python3
"""
SLC7A11 and survival in glioma - is the published association real, or is it
IDH status wearing a disguise?

WHAT THIS ASKS
--------------
The literature reports that high SLC7A11 predicts poor survival in glioma.
But high-SLC7A11 tumours are mostly glioblastoma, and glioblastoma is mostly
IDH-wild-type, and IDH-wild-type is the lethal disease. So the association may
simply be rediscovering IDH status.

The only way to tell is to hold IDH constant: ask whether SLC7A11 carries
outcome information INSIDE each IDH stratum, where that confound is gone.

Four models are fitted, and the comparison between them IS the result:

  A  across strata, IDH NOT adjusted   - reproduces the published association
  B  across strata, IDH adjusted       - does it survive controlling for IDH?
  C  within each stratum separately    - the decisive test
  D  SLC7A11 x IDH interaction         - does the effect differ by stratum?

A hazard ratio ABOVE 1 means more SLC7A11 goes with a higher risk of dying,
which is the direction the literature reports and the direction the ferroptosis
argument predicts (more cystine import, more glutathione, less ferroptosis,
more aggressive tumour).

HOW TO READ THE VERDICT
-----------------------
  * Model C significant in at least one stratum with adequate events
      -> the association is NOT just IDH. SLC7A11 carries outcome information
         of its own, and the ferroptosis story is worth pursuing.
  * Model A significant but B and C are not
      -> the published association is IDH status. SLC7A11 adds nothing once
         you know whether the tumour is IDH-mutant. Report that plainly: it is
         a useful negative and it is cheap to get wrong.

EVENTS, NOT PATIENTS, ARE WHAT POWER THIS. A stratum with fewer than 10 deaths
is reported as underpowered rather than null - it is an absent test, not a
negative one.

USAGE
-----
  python3 slc7a11_survival.py \
      --expression TCGA.GBMLGG.sampleMap_HiSeqV2 \
      --mutations  lgggbm_tcga_pub/data_mutations.txt \
      --clinical   lgggbm_tcga_pub/data_clinical_patient.txt \
      --outdir     results/slc7a11_survival

Optional:
  --gene SLC7A11      any gene symbol; SLC7A11 is the default
  --include-tp53-mut  keep TP53-mutant tumours too (default: TP53-wild-type only)

Needs track_a_tumour_cohorts.py in the same folder - it reuses that script's
file readers, so identifier handling and covariates match your other results
exactly. Install lifelines first:  pip3 install lifelines
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

try:
    from track_a_tumour_cohorts import (
        Log, load_expression, load_mutation_status, load_clinical,
        build_scores, normalise_ids, find_field, print_contract, PALETTE)
except ImportError:
    sys.exit("FATAL: put this script in the same folder as "
             "track_a_tumour_cohorts.py - it reuses that script's file readers "
             "so that identifiers and covariates match your other results.")


def fit(d, terms, log, label):
    """Cox model. Returns (hazard ratio, lo, hi, p) for the gene term."""
    from lifelines import CoxPHFitter
    cols = ["time", "event"] + terms
    dd = d[[c for c in cols if c in d.columns]].dropna()
    dd = dd[dd.time > 0]
    n, ev = len(dd), int(dd.event.sum())
    if n < 40 or ev < 10:
        log(f"  {label}")
        log(f"    n = {n}, deaths = {ev} - UNDERPOWERED, not fitted.")
        log("    Survival analysis is powered by deaths, not patients. Fewer")
        log("    than 10 events cannot resolve anything, so this is an absent")
        log("    test rather than a negative one. Report it as such.")
        return dict(model=label, n=n, events=ev, hr=np.nan, lo=np.nan,
                    hi=np.nan, p=np.nan, note="underpowered, not fitted")
    try:
        cph = CoxPHFitter()
        cph.fit(dd, duration_col="time", event_col="event")
    except Exception as ex:
        log(f"  {label}: model failed ({ex})")
        return dict(model=label, n=n, events=ev, hr=np.nan, lo=np.nan,
                    hi=np.nan, p=np.nan, note=f"failed: {ex}")
    s = cph.summary.loc["gene"]
    hr = float(s["exp(coef)"])
    lo = float(s["exp(coef) lower 95%"])
    hi = float(s["exp(coef) upper 95%"])
    p = float(s["p"])
    log(f"  {label}")
    log(f"    n = {n}, deaths = {ev}")
    log(f"    HR = {hr:.2f}  [{lo:.2f}, {hi:.2f}]   p = {p:.3g}")
    log(f"    adjusted for: {', '.join(t for t in terms if t != 'gene')}")
    direction = ("MORE of the gene goes with HIGHER risk of dying"
                 if hr > 1 else "MORE of the gene goes with LOWER risk of dying")
    log(f"    direction: {direction}")
    if p >= 0.05:
        log("    not significant: the interval crosses 1, so these data do not")
        log("    establish a relationship in either direction.")
    return dict(model=label, n=n, events=ev, hr=hr, lo=lo, hi=hi, p=p,
                note="Cox, covariate-adjusted")


def main():
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--expression", required=True)
    ap.add_argument("--mutations", required=True)
    ap.add_argument("--clinical", required=True)
    ap.add_argument("--gene", default="SLC7A11")
    ap.add_argument("--include-tp53-mut", action="store_true")
    ap.add_argument("--outdir", default="results/slc7a11_survival")
    args = ap.parse_args()

    out = Path(args.outdir)
    out.mkdir(parents=True, exist_ok=True)
    log = Log()
    print_contract(log, "SLC7A11 AND SURVIVAL - is the association just IDH?")

    gene = args.gene.strip().upper()
    log(f"GENE UNDER TEST: {gene}")
    log("=" * 70)
    log("The question is NOT whether this gene predicts survival across glioma.")
    log("It is whether it still does once IDH status is held constant. If it")
    log("does not, the published association is IDH wearing a disguise.")
    log("")

    try:
        import lifelines  # noqa: F401
    except ImportError:
        log("FATAL: lifelines is not installed, and this analysis needs it.")
        log("       Install it with:   pip3 install lifelines")
        log.save(out / "slc7a11_survival_log.txt")
        return 2

    expr = load_expression(args.expression, log)
    muts = load_mutation_status(args.mutations, log)
    clin = load_clinical(args.clinical, log)
    scores, _ = build_scores(expr, log)
    scores.index = normalise_ids(scores.index)
    scores = scores[~scores.index.duplicated()]

    if gene not in expr.index:
        log("")
        log(f"FATAL: '{gene}' is not a row in the expression matrix.")
        near = [str(i) for i in expr.index if gene[:4] in str(i).upper()][:12]
        if near:
            log(f"       Rows with a similar name: {near}")
            log("       TCGA Xena files sometimes use an older symbol - TIGAR is")
            log("       filed as C12orf5, for instance. Try --gene with the name")
            log("       that actually appears above.")
        log.save(out / "slc7a11_survival_log.txt")
        return 2

    g = expr.loc[gene]
    if isinstance(g, pd.DataFrame):
        log(f"  note: {gene} appears {len(g)} times in the matrix; using the first")
        g = g.iloc[0]
    g.index = normalise_ids(g.index)
    g = g[~g.index.duplicated()]
    g = pd.to_numeric(g, errors="coerce")
    g = (g - g.mean()) / g.std()          # z-score: HR is per 1 SD of the gene

    df = scores.join(muts, how="inner")
    df["gene"] = g.reindex(df.index)
    clin = clin.reindex(df.index)

    tcol = find_field(clin, r"os_months", r"overall.?survival.*month",
                      r"days_to_death", r"^os_time", r"survival.*time", r"time")
    ecol = find_field(clin, r"os_status", r"vital.?status", r"^event", r"death")
    if tcol is None or ecol is None:
        log(f"FATAL: survival columns not found. time={tcol} event={ecol}")
        log.save(out / "slc7a11_survival_log.txt")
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
        gg = clin[grade].astype(str).str.extract(r"(\d|I{1,3}V?|IV)")[0]
        df["grade"] = pd.to_numeric(
            gg.replace({"I": 1, "II": 2, "III": 3, "IV": 4}
                       ).infer_objects(copy=False), errors="coerce")

    if not args.include_tp53_mut:
        before = len(df)
        df = df[df.TP53_mut == 0]
        log(f"  restricted to TP53-wild-type tumours: {len(df)} of {before}")
        log("  (the same restriction as Part 1, so results are comparable)")
    else:
        log("  TP53-mutant tumours INCLUDED (--include-tp53-mut)")

    covars = [c for c in ["proliferation", "neuronal", "age", "grade"]
              if c in df.columns]
    log(f"  covariates available: {covars}")
    log(f"  IDH-mutant: {int(df.IDH_mut.sum())} | "
        f"IDH-wild-type: {int((df.IDH_mut == 0).sum())}")
    log("")
    log(f"Hazard ratios are per 1 standard deviation of {gene} expression.")
    log("")

    rows = []

    log("-" * 70)
    log("MODEL A - across strata, IDH NOT adjusted")
    log("  This is the published analysis. It CANNOT separate the gene from")
    log("  IDH status, so a significant result here proves nothing on its own.")
    rows.append(fit(df, ["gene"] + covars, log, "A: across strata, IDH not adjusted"))
    log("")

    log("-" * 70)
    log("MODEL B - across strata, IDH adjusted")
    log("  Same patients, with IDH status in the model. If the gene's effect")
    log("  collapses between A and B, the association was IDH.")
    rows.append(fit(df, ["gene", "IDH_mut"] + covars, log,
                    "B: across strata, IDH adjusted"))
    log("")

    log("-" * 70)
    log("MODEL C - WITHIN each IDH stratum - THE DECISIVE TEST")
    log("  IDH is held constant by construction here, so anything the gene")
    log("  explains is its own.")
    for name, sub in [("IDH-mutant", df[df.IDH_mut == 1]),
                      ("IDH-wild-type", df[df.IDH_mut == 0])]:
        rows.append(fit(sub, ["gene"] + covars, log, f"C: {name} only"))
    log("")

    log("-" * 70)
    log("MODEL D - does the gene's effect DIFFER between strata?")
    log("  Two separate models being significant and non-significant is NOT")
    log("  evidence that they differ. Only an explicit interaction term tests")
    log("  that, and this is it.")
    dd = df.copy()
    dd["gene_x_IDH"] = dd["gene"] * dd["IDH_mut"]
    from lifelines import CoxPHFitter
    cols = ["time", "event", "gene", "IDH_mut", "gene_x_IDH"] + covars
    d4 = dd[[c for c in cols if c in dd.columns]].dropna()
    d4 = d4[d4.time > 0]
    if len(d4) >= 40 and d4.event.sum() >= 10:
        try:
            cph = CoxPHFitter()
            cph.fit(d4, duration_col="time", event_col="event")
            s = cph.summary.loc["gene_x_IDH"]
            log(f"  interaction {gene} x IDH:  HR = {float(s['exp(coef)']):.2f} "
                f"[{float(s['exp(coef) lower 95%']):.2f}, "
                f"{float(s['exp(coef) upper 95%']):.2f}]  p = {float(s['p']):.3g}")
            log(f"    n = {len(d4)}, deaths = {int(d4.event.sum())}")
            if float(s["p"]) >= 0.05:
                log("    not significant: these data do not show the gene")
                log("    behaving differently in IDH-mutant and IDH-wild-type")
                log("    tumours, whatever the two separate models suggest.")
            rows.append(dict(model="D: gene x IDH interaction", n=int(len(d4)),
                             events=int(d4.event.sum()),
                             hr=float(s["exp(coef)"]),
                             lo=float(s["exp(coef) lower 95%"]),
                             hi=float(s["exp(coef) upper 95%"]),
                             p=float(s["p"]), note="interaction term"))
        except Exception as ex:
            log(f"  interaction model failed ({ex})")
    else:
        log("  too few events for an interaction test")
    log("")

    res = pd.DataFrame(rows)
    res.insert(0, "gene", gene)
    res.to_csv(out / f"{gene}_survival_results.csv", index=False)

    # ---------------- verdict ----------------
    def get(label):
        r = res[res.model.str.startswith(label)]
        return r.iloc[0] if len(r) else None

    a, b = get("A:"), get("B:")
    within = res[res.model.str.startswith("C:")]
    powered = within[within.events >= 10]
    sig_within = powered[powered.p < 0.05] if len(powered) else powered

    log("=" * 70)
    log("VERDICT")
    log("=" * 70)
    if len(sig_within):
        log(f"{gene} CARRIES OUTCOME INFORMATION OF ITS OWN.")
        log("")
        log("It predicts survival inside at least one IDH stratum, where IDH")
        log("status cannot be the explanation:")
        for _, r in sig_within.iterrows():
            log(f"    {r.model}: HR = {r.hr:.2f} [{r.lo:.2f}, {r.hi:.2f}], "
                f"p = {r.p:.3g}, {int(r.events)} deaths")
        log("")
        log("This is the result that would justify pursuing the ferroptosis")
        log("hypothesis. It does NOT show the gene causes the outcome - an")
        log("association inside a stratum is still an association, and a")
        log("slow-growing tumour needs less cystine, so the arrow could run")
        log("either way. But it does rule out the simplest alternative, which")
        log("is that the published finding is IDH status relabelled.")
    elif len(powered) == 0:
        log("NO TEST WAS POSSIBLE.")
        log("")
        log("Neither stratum had enough deaths to fit a model. This is not a")
        log("negative result - nothing was tested. Report the event counts and")
        log("say the question is unanswerable in this cohort.")
    else:
        log(f"{gene} DOES NOT PREDICT OUTCOME ONCE IDH IS HELD CONSTANT.")
        log("")
        if a is not None and not np.isnan(a.hr):
            log(f"    Model A (IDH ignored):  HR = {a.hr:.2f}, p = {a.p:.3g}")
        if b is not None and not np.isnan(b.hr):
            log(f"    Model B (IDH adjusted): HR = {b.hr:.2f}, p = {b.p:.3g}")
        for _, r in powered.iterrows():
            log(f"    {r.model}: HR = {r.hr:.2f}, p = {r.p:.3g}, "
                f"{int(r.events)} deaths")
        log("")
        log("Read this as: the published survival association is largely IDH")
        log("status. Once you know whether a tumour is IDH-mutant, this gene")
        log("adds nothing further about how the patient will do.")
        log("")
        log("That is a real and reportable finding, and it is worth stating")
        log("plainly rather than quietly dropping. It does NOT refute the")
        log("ferroptosis biology - a gene can matter mechanistically without")
        log("its bulk expression predicting survival - but it removes the")
        log("survival argument from the case you can make.")
        if len(powered) < 2:
            log("")
            log("Note: only one stratum was testable, so this verdict rests on")
            log("that stratum alone. Say which one.")
    log("=" * 70)
    log("")
    log("WHAT THIS CANNOT TELL YOU, whichever way it came out:")
    log(f"  * whether {gene} CAUSES anything. IDH-mutant gliomas divide far")
    log("    more slowly, and dividing cells need cystine and glutathione, so")
    log("    low expression may be a consequence of indolence, not its cause.")
    log("    Adjusting for proliferation helps and is done here, but a module")
    log("    score is a crude proxy for how fast a tumour is actually growing.")
    log(f"  * whether the effect runs through ferroptosis. {gene} also exports")
    log("    glutamate, which damages surrounding brain and is independently")
    log("    tied to seizures and invasion. That is a competing mechanism for")
    log("    the same association.")
    log("  * anything about tumour versus NORMAL brain. Every comparison here")
    log("    is tumour against tumour.")

    # ---------------- figure ----------------
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        p = res[~res.hr.isna()]
        if len(p):
            fig, ax = plt.subplots(figsize=(9, 0.9 * len(p) + 2.2))
            y = np.arange(len(p))[::-1]
            colour = [PALETTE.get("accent", "#B4531A") if m.startswith("C:")
                      else PALETTE.get("ink", "#16202C") for m in p.model]
            ax.hlines(y, p.lo, p.hi, color="#D8D4CA", lw=2.5, zorder=1)
            ax.scatter(p.hr, y, s=90, c=colour, zorder=2)
            ax.axvline(1, color="#16202C", lw=1.2)
            ax.set_yticks(y)
            ax.set_yticklabels([f"{m}\n({int(e)} deaths)"
                                for m, e in zip(p.model, p.events)], fontsize=9)
            ax.set_xscale("log")
            ax.set_xlabel(f"hazard ratio per SD of {gene} (95% CI)")
            ax.set_title(f"{gene} and survival — across strata vs within strata",
                         fontsize=11)
            fig.tight_layout()
            fig.savefig(out / f"{gene}_survival_figure.png", dpi=170)
            plt.close(fig)
            log("")
            log(f"figure: {(out / f'{gene}_survival_figure.png').resolve()}")
            log("  orange points are the within-stratum models - the ones that")
            log("  matter. If those cross 1 while the across-strata models do")
            log("  not, you are looking at confounding.")
    except Exception as ex:
        log(f"(figure skipped: {ex})")

    log("")
    log(f"results: {(out / f'{gene}_survival_results.csv').resolve()}")
    log.save(out / f"{gene}_survival_log.txt")
    print(f"\nWritten to {out.resolve()}/")
    return 0


if __name__ == "__main__":
    sys.exit(main())
