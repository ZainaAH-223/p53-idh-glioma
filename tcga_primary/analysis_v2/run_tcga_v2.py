#!/usr/bin/env python3
"""
TCGA GBM/LGG under the v2 gene-set contract.

Runs, in one pass:
  1. the main model            - canonical, metabolic, and the canonical-minus-
                                 metabolic contrast, regressed on IDH
  2. WHO 2021 subtypes         - counts, then each IDH-mutant subtype against
                                 the IDH-wild-type reference
  4. survival (optional)       - p53 scores against overall survival, inside
                                 each IDH group
and a set of pre-declared sensitivity analyses that leave the locked contract
untouched but show how much it is carrying (--sensitivities).

Everything the contract fixes - gene sets, signs, scoring, population, model,
the selectivity test - is read from gene_sets_v2.json at run time. Nothing is
hard-coded here, so editing the JSON is the only way to change the analysis,
and the log records the contract hash so two runs can be compared.

WHAT THE CONTRACT SAYS, AND WHAT THAT MEANS IN CODE
---------------------------------------------------
scoring          z-score each gene across tumours in the cohort, multiply by
                 its sign, average the genes in the set. SLC7A11 carries
                 sign -1 because p53 represses it, so its low expression is
                 read as HIGH p53 output.
selectivity_test the contrast (canonical - metabolic) is computed per tumour
                 and regressed on IDH with the same covariates. This is the
                 difference-in-differences, and it is the ONLY number that
                 tests selectivity. "Canonical is significant and metabolic is
                 not" is not a test of difference.
                 It also avoids a trap: in a stacked two-outcome model the
                 covariates must each be interacted with the outcome, or their
                 differential effects are loaded onto the interaction term.
                 Differencing per tumour removes that failure mode entirely.
population       primary tumours, TP53-wild-type only.
model            OLS with HC3 robust standard errors;
                 outcome ~ IDH + age + sex + grade + proliferation + neuronal.

DATA THIS NEEDS, AND WHERE IT COMES FROM
----------------------------------------
  --expression   UCSC Xena, TCGA.GBMLGG.sampleMap_HiSeqV2
                 NOT in the cBioPortal tarball. The tarball carries mutations,
                 CNA and clinical only. Download it from Xena separately.
  --mutations    lgggbm_tcga_pub/data_mutations.txt
  --clinical     lgggbm_tcga_pub/data_clinical_patient.txt   (AGE, SEX, survival)
  --samples      lgggbm_tcga_pub/data_clinical_sample.txt    (GRADE, subtype)

GRADE LIVES IN THE SAMPLE FILE, NOT THE PATIENT FILE. Earlier runs of the
older scripts pointed only at the patient file, found no grade column and
silently dropped it from the model. The contract requires grade, so --samples
is mandatory.

USAGE
-----
  python3 run_tcga_v2.py \
      --genes      gene_sets_v2.json \
      --expression TCGA.GBMLGG.sampleMap_HiSeqV2 \
      --mutations  lgggbm_tcga_pub/data_mutations.txt \
      --clinical   lgggbm_tcga_pub/data_clinical_patient.txt \
      --samples    lgggbm_tcga_pub/data_clinical_sample.txt \
      --outdir     results/tcga_v2 \
      --sensitivities --survival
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

# --------------------------------------------------------------------------
# logging
# --------------------------------------------------------------------------


class Log:
    def __init__(self):
        self.lines = []

    def __call__(self, msg=""):
        print(msg, flush=True)
        self.lines.append(str(msg))

    def save(self, path):
        Path(path).write_text("\n".join(self.lines) + "\n")


# --------------------------------------------------------------------------
# readers
# --------------------------------------------------------------------------


def read_cbio(path, log, what):
    """cBioPortal clinical files carry 4 commented header rows before the real
    header. Reading them naively puts a '#Sample Identifier' row in as data and
    every column comes back as text."""
    n_hash = 0
    with open(path, "r", errors="replace") as fh:
        for line in fh:
            if line.startswith("#"):
                n_hash += 1
            else:
                break
    df = pd.read_csv(path, sep="\t", skiprows=n_hash, low_memory=False)
    log(f"  {what}: {df.shape[0]} rows x {df.shape[1]} cols "
        f"({n_hash} comment lines skipped)")
    return df


def patient_stem(ids):
    """TCGA-02-0001-01 -> TCGA-02-0001. Leaves non-TCGA identifiers alone."""
    out = []
    for s in ids:
        s = str(s).strip().replace(".", "-")
        m = re.match(r"^(TCGA-[A-Z0-9]{2}-[A-Z0-9]{4})", s, re.I)
        out.append(m.group(1).upper() if m else s.upper())
    return out


def sample_type_code(ids):
    """The two digits after the patient stem: 01 primary, 02 recurrent,
    11 normal. Missing where the barcode is already trimmed."""
    out = []
    for s in ids:
        s = str(s).strip().replace(".", "-")
        m = re.match(r"^TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}-(\d{2})", s, re.I)
        out.append(m.group(1) if m else None)
    return out


def load_expression(path, log, primary_only=True):
    log("Expression matrix")
    df = pd.read_csv(path, sep="\t", index_col=0, low_memory=False)
    log(f"  raw: {df.shape[0]} rows x {df.shape[1]} columns")

    codes = sample_type_code(df.columns)
    n_typed = sum(c is not None for c in codes)
    if primary_only and n_typed:
        keep = [c is None or c == "01" for c in codes]
        dropped = sum(not k for k in keep)
        df = df.loc[:, keep]
        log(f"  primary tumours only: dropped {dropped} non-'-01' samples "
            f"(recurrences, normals)")
        if dropped == 0:
            log("    note: no sample-type suffixes to drop. If these barcodes "
                "were pre-trimmed, the primary-only restriction could not be "
                "applied here - say so rather than claiming it was.")
    elif primary_only:
        log("  primary-only requested but the columns carry no sample-type "
            "suffix, so the restriction could NOT be applied. Report this.")

    df.index = [str(i).strip().upper() for i in df.index]
    df.columns = patient_stem(df.columns)
    dup = df.columns.duplicated()
    if dup.any():
        log(f"  dropped {int(dup.sum())} duplicate patient identifiers "
            f"(kept the first of each)")
        df = df.loc[:, ~dup]
    df = df.apply(pd.to_numeric, errors="coerce")
    log(f"  usable: {df.shape[0]} genes x {df.shape[1]} patients")
    return df


def load_mutations(path, log):
    """TP53 / IDH1 / IDH2 status from the MAF. Silent and non-coding variants
    are dropped: a synonymous change is not a loss of function, and counting it
    would move tumours into the wrong group."""
    log("Mutation calls (MAF)")
    n_hash = 0
    with open(path, "r", errors="replace") as fh:
        for line in fh:
            if line.startswith("#"):
                n_hash += 1
            else:
                break
    maf = pd.read_csv(path, sep="\t", skiprows=n_hash, low_memory=False)
    cls = next((c for c in maf.columns
                if c.lower() in ("variant_classification", "variantclassification")), None)
    if cls:
        silent = {"silent", "intron", "3'utr", "5'utr", "3'flank", "5'flank",
                  "rna", "igr", "lincrna"}
        before = len(maf)
        maf = maf[~maf[cls].astype(str).str.lower().isin(silent)]
        log(f"  dropped {before - len(maf)} silent / non-coding variants")
    gene_col = next((c for c in maf.columns
                     if c.lower() in ("hugo_symbol", "gene", "symbol")), maf.columns[0])
    samp_col = next((c for c in maf.columns
                     if "tumor_sample" in c.lower() or c.lower() == "sample_id"),
                    maf.columns[-1])
    maf["_p"] = patient_stem(maf[samp_col])
    pts = sorted(maf["_p"].unique())
    out = pd.DataFrame(index=pts)
    for g in ("TP53", "IDH1", "IDH2"):
        hit = set(maf.loc[maf[gene_col].astype(str).str.upper() == g, "_p"])
        out[g] = [p in hit for p in pts]
    log(f"  {len(out)} patients; TP53 {int(out.TP53.sum())}, "
        f"IDH1 {int(out.IDH1.sum())}, IDH2 {int(out.IDH2.sum())}")
    return out


# --------------------------------------------------------------------------
# scoring
# --------------------------------------------------------------------------


def zscore_rows(df):
    mu = df.mean(axis=1)
    sd = df.std(axis=1).replace(0, np.nan)
    return df.sub(mu, axis=0).div(sd, axis=0)


def score_set(expr, genes_signed, aliases, log, label):
    """Contract scoring: z-score each gene across tumours, multiply by its
    sign, average. Returns (score, used, missing)."""
    used, missing, signs = [], [], {}
    for g, sign in genes_signed.items():
        name = None
        if g.upper() in expr.index:
            name = g.upper()
        else:
            for alt in aliases.get(g, []):
                if alt.upper() in expr.index:
                    name = alt.upper()
                    log(f"    {g} not present; using documented alias {alt}")
                    break
        if name is None:
            missing.append(g)
        else:
            used.append(name)
            signs[name] = sign
    if not used:
        raise SystemExit(f"FATAL: no genes of set '{label}' found in the matrix.")
    z = zscore_rows(expr.loc[used])
    for n, s in signs.items():
        if s != 1:
            z.loc[n] = z.loc[n] * s
    flipped = [n for n, s in signs.items() if s == -1]
    log(f"  {label}: {len(used)}/{len(genes_signed)} genes used {sorted(used)}")
    if flipped:
        log(f"    sign-flipped (p53 represses these): {sorted(flipped)}")
    if missing:
        log(f"    MISSING: {sorted(missing)} - report this, it changes the score")
    return z.mean(axis=0), used, missing


# --------------------------------------------------------------------------
# modelling
# --------------------------------------------------------------------------


def ols(df, outcome, exposure, covars, log, label, show=True):
    import statsmodels.api as sm
    cols = [outcome, exposure] + covars
    d = df[[c for c in cols if c in df.columns]].dropna()
    if len(d) < 30:
        log(f"  {label}: only {len(d)} complete cases - not fitted")
        return dict(model=label, n=len(d), beta=np.nan, se=np.nan,
                    lo=np.nan, hi=np.nan, p=np.nan, note="too few complete cases")
    X = sm.add_constant(d[[exposure] + [c for c in covars if c in d.columns]].astype(float))
    m = sm.OLS(d[outcome].astype(float), X).fit(cov_type="HC3")
    b = float(m.params[exposure])
    se = float(m.bse[exposure])
    p = float(m.pvalues[exposure])
    lo, hi = b - 1.96 * se, b + 1.96 * se
    if show:
        log(f"  {label}")
        log(f"    n = {len(d)}   beta = {b:+.3f}  [{lo:+.3f}, {hi:+.3f}]  "
            f"SE {se:.3f}  p = {p:.3g}")
    return dict(model=label, n=int(len(d)), beta=b, se=se, lo=lo, hi=hi, p=p,
                note="OLS HC3")


def run_block(df, exposure, covars, log, tag, show=True):
    """The three contract outcomes for one exposure."""
    rows = []
    for outcome, name in (("canonical", "canonical arm"),
                          ("metabolic", "metabolic arm"),
                          ("contrast", "CONTRAST (canonical - metabolic)")):
        r = ols(df, outcome, exposure, covars, log, f"{tag} | {name}", show)
        r["outcome"] = outcome
        r["exposure"] = exposure
        rows.append(r)
    return rows


# --------------------------------------------------------------------------
# main
# --------------------------------------------------------------------------


def main():
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--genes", required=True, help="gene_sets_v2.json")
    ap.add_argument("--expression", required=True, help="Xena HiSeqV2 matrix")
    ap.add_argument("--mutations", required=True, help="data_mutations.txt")
    ap.add_argument("--clinical", required=True, help="data_clinical_patient.txt")
    ap.add_argument("--samples", required=True, help="data_clinical_sample.txt")
    ap.add_argument("--outdir", default="results/tcga_v2")
    ap.add_argument("--idh-source", choices=["curated", "maf"], default="curated",
                    help="curated = IDH_STATUS column (default); maf = IDH1/IDH2 calls")
    ap.add_argument("--sensitivities", action="store_true")
    ap.add_argument("--survival", action="store_true")
    ap.add_argument("--keep-nonprimary", action="store_true")
    args = ap.parse_args()

    out = Path(args.outdir)
    out.mkdir(parents=True, exist_ok=True)
    log = Log()

    # ---- contract ----------------------------------------------------
    contract = json.loads(Path(args.genes).read_text())
    # The hash MUST match the one Track B and ANALYSIS_CONTRACT_v2.md print.
    # They fingerprint the CANONICAL json (sorted keys, 2-space indent), not the
    # raw file bytes - so whitespace or key order in the file cannot change it.
    # Hashing the bytes instead gives a different value for the same contract,
    # which defeats the only purpose the hash has.
    chash = hashlib.sha256(
        json.dumps(contract, indent=2, sort_keys=True).encode()).hexdigest()[:12]
    log("=" * 72)
    log("  TCGA GBM/LGG under the v2 gene-set contract")
    log(f"  contract file : {Path(args.genes).name}")
    log(f"  contract hash : {chash}")
    log(f"  version {contract.get('contract_version')} locked "
        f"{contract.get('date_locked')}")
    log("  Both partners must see this same hash before comparing numbers.")
    log("=" * 72)
    log("")
    log(f"  population       : {contract.get('population')}")
    log(f"  model            : {contract.get('model')}")
    log(f"  scoring          : {contract.get('scoring')}")
    log(f"  selectivity test : {contract.get('selectivity_test')}")
    log(f"  match rule       : {contract.get('match_rule')}")
    log("")

    sets = contract["sets"]
    aliases = contract.get("gene_aliases", {})
    min_idh = int(contract.get("min_idh_mutant", 5))

    # ---- data --------------------------------------------------------
    expr = load_expression(args.expression, log,
                           primary_only=not args.keep_nonprimary)
    muts = load_mutations(args.mutations, log)
    log("Clinical")
    pat = read_cbio(args.clinical, log, "patient file")
    smp = read_cbio(args.samples, log, "sample file")
    pat.index = patient_stem(pat["PATIENT_ID"])
    smp.index = patient_stem(smp["PATIENT_ID"] if "PATIENT_ID" in smp.columns
                             else smp["SAMPLE_ID"])
    smp = smp[~smp.index.duplicated()]
    log("")

    # ---- scores ------------------------------------------------------
    log("Gene-set scores")
    scores, used_map = {}, {}
    for name, spec in sets.items():
        s, used, _ = score_set(expr, spec["genes"], aliases, log, name)
        scores[name] = s
        used_map[name] = used
    S = pd.DataFrame(scores)
    S["contrast"] = S["canonical"] - S["metabolic"]
    log("  contrast = canonical - metabolic, computed per tumour")
    log("")

    # ---- assemble ----------------------------------------------------
    df = S.join(muts, how="inner")
    df["age"] = pd.to_numeric(pat.reindex(df.index).get("AGE"), errors="coerce")
    sex = pat.reindex(df.index).get("SEX")
    df["sex"] = (sex.astype(str).str.strip().str.lower() == "male").astype(float)
    df.loc[sex.isna() | (sex.astype(str).str.strip() == ""), "sex"] = np.nan
    gr = smp.reindex(df.index).get("GRADE")
    df["grade"] = pd.to_numeric(
        gr.astype(str).str.extract(r"G?(\d)")[0], errors="coerce")
    df["subtype"] = smp.reindex(df.index).get("IDH_CODEL_SUBTYPE")
    curated = smp.reindex(df.index).get("IDH_STATUS").astype(str).str.strip().str.lower()
    df["idh_curated"] = np.where(curated == "mutant", 1.0,
                                 np.where(curated == "wt", 0.0, np.nan))
    df["idh_maf"] = (df["IDH1"] | df["IDH2"]).astype(float)

    agree = df[["idh_curated", "idh_maf"]].dropna()
    if len(agree):
        same = int((agree.idh_curated == agree.idh_maf).sum())
        log(f"IDH call agreement: {same}/{len(agree)} "
            f"({100*same/len(agree):.1f}%) between the curated IDH_STATUS "
            f"column and the MAF")
        if same < len(agree):
            log(f"  {len(agree)-same} disagree. The curated column is the "
                f"WHO-relevant call and is the default here; --idh-source maf "
                f"switches.")
    df["IDH"] = df["idh_curated"] if args.idh_source == "curated" else df["idh_maf"]
    log(f"  using IDH from: {args.idh_source}")
    log("")

    # ---- population ---------------------------------------------------
    before = len(df)
    df = df[df.TP53 == 0]
    log(f"Population: TP53-wild-type only - {len(df)} of {before} tumours")
    n_idh = int(df.IDH.sum(skipna=True))
    log(f"  IDH-mutant {n_idh} | IDH-wild-type "
        f"{int((df.IDH == 0).sum())} | IDH unknown {int(df.IDH.isna().sum())}")
    if n_idh < min_idh:
        log(f"  STOP: fewer than {min_idh} IDH-mutant tumours. The contract's "
            f"floor is not met; report counts, not estimates.")
        log.save(out / "tcga_v2_log.txt")
        return 2
    log("")

    covars = [c for c in ["age", "sex", "grade", "proliferation", "neuronal"]
              if c in df.columns and df[c].notna().sum() > 0]
    log(f"Covariates in the model: {covars}")
    missing_cov = [c for c in ["age", "sex", "grade", "proliferation", "neuronal"]
                   if c not in covars]
    if missing_cov:
        log(f"  WARNING: the contract names {missing_cov}, which could not be "
            f"built. The model is NOT the one the contract specifies - say so.")
    log("")

    results = []

    # ---- 1. main model -------------------------------------------------
    log("=" * 72)
    log("1. MAIN MODEL - the whole cohort")
    log("=" * 72)
    log("  beta is the IDH-mutant minus IDH-wild-type difference in module")
    log("  score, in z units, adjusted for the covariates above.")
    log("  The CONTRAST row is the selectivity test. It is the only line that")
    log("  can support the word 'selective'.")
    log("")
    results += run_block(df, "IDH", covars, log, "main")
    log("")
    con = [r for r in results if r["outcome"] == "contrast"][0]
    if np.isfinite(con["p"]):
        if con["p"] < 0.05 and con["beta"] < 0:
            log("  -> The contrast is negative and significant: the canonical arm")
            log("     falls FURTHER than the metabolic arm, which is the direction")
            log("     the selective-loss hypothesis predicts.")
        elif con["p"] < 0.05:
            log("  -> The contrast is significant but POSITIVE: the metabolic arm")
            log("     falls further. That is the opposite of the hypothesis.")
        else:
            log("  -> The contrast is not significant. Whatever each arm does on")
            log("     its own, these data do not show the two arms differing.")
    log("")

    # ---- 2. WHO 2021 subtypes -------------------------------------------
    log("=" * 72)
    log("2. WHO 2021 SUBTYPES")
    log("=" * 72)
    counts = df["subtype"].fillna("unknown").value_counts()
    log("  Tumours per subtype (TP53-wild-type only):")
    names = {"IDHmut-codel": "Oligodendroglioma, IDH-mut 1p/19q-codeleted",
             "IDHmut-non-codel": "Astrocytoma, IDH-mutant",
             "IDHwt": "Glioblastoma, IDH-wildtype"}
    for k, v in counts.items():
        log(f"    {k:<20} {v:>4}   {names.get(k, '')}")
    log("")
    log("  NOTE ON WHAT IS ESTIMABLE HERE.")
    log("  'The IDH effect within astrocytoma' cannot be estimated: every")
    log("  astrocytoma is IDH-mutant, so there is no IDH contrast inside it.")
    log("  The same is true of oligodendroglioma. What IS estimable, and what")
    log("  the question is really asking, is each IDH-mutant subtype against")
    log("  the IDH-wild-type group. That is what follows.")
    log("")
    log("  This matters because IDH-mutant TP53-wild-type tumours are heavily")
    log("  enriched for oligodendroglioma - astrocytomas are usually TP53-")
    log("  mutant and so are removed by the population restriction. If the")
    log("  effect appears only in the codel arm, the finding may be")
    log("  oligodendroglioma biology rather than IDH biology.")
    log("")
    for key, label in (("IDHmut-non-codel", "astrocytoma vs IDH-wild-type"),
                       ("IDHmut-codel", "oligodendroglioma vs IDH-wild-type")):
        sub = df[df["subtype"].isin([key, "IDHwt"])].copy()
        sub["IDH"] = (sub["subtype"] == key).astype(float)
        n_case = int(sub["IDH"].sum())
        log(f"  --- {label} ---")
        log(f"      {n_case} {key} vs {int((sub['IDH']==0).sum())} IDHwt")
        if n_case < min_idh:
            log(f"      fewer than {min_idh} cases - not fitted")
            continue
        for r in run_block(sub, "IDH", covars, log, label):
            r["subtype"] = key
            results.append(r)
        log("")

    # ---- 4. survival ------------------------------------------------------
    if args.survival:
        log("=" * 72)
        log("4. SURVIVAL - p53 scores against overall survival, within IDH groups")
        log("=" * 72)
        try:
            from lifelines import CoxPHFitter
        except ImportError:
            log("  lifelines is not installed. Run: pip3 install lifelines")
        else:
            t = pd.to_numeric(pat.reindex(df.index).get("OS_MONTHS"), errors="coerce")
            e = pat.reindex(df.index).get("OS_STATUS").astype(str).str.lower()
            ev = e.str.contains("dece|dead|^1:|^1$", regex=True).astype(float)
            ev[e.isin(["nan", ""])] = np.nan
            df["time"], df["event"] = t, ev
            log("  Stratified by IDH because IDH is itself a powerful")
            log("  prognostic marker: comparing across strata would rediscover")
            log("  it rather than tell you anything about the score.")
            log("  Power comes from DEATHS, not patients. Under 10 events is an")
            log("  absent test, not a negative one.")
            log("")
            for gname, sub in (("IDH-mutant", df[df.IDH == 1]),
                               ("IDH-wild-type", df[df.IDH == 0])):
                for outcome in ("canonical", "metabolic"):
                    cols = ["time", "event", outcome] + covars
                    d = sub[[c for c in cols if c in sub.columns]].dropna()
                    d = d[d.time > 0]
                    ev_n = int(d.event.sum()) if len(d) else 0
                    lab = f"{gname} | {outcome}"
                    if len(d) < 40 or ev_n < 10:
                        log(f"  {lab}: n = {len(d)}, deaths = {ev_n} "
                            f"- UNDERPOWERED, not fitted")
                        results.append(dict(model=f"survival {lab}", n=len(d),
                                            events=ev_n, note="underpowered"))
                        continue
                    try:
                        cph = CoxPHFitter().fit(d, "time", "event")
                        s = cph.summary.loc[outcome]
                        log(f"  {lab}: n = {len(d)}, deaths = {ev_n}")
                        log(f"    HR = {float(s['exp(coef)']):.2f} "
                            f"[{float(s['exp(coef) lower 95%']):.2f}, "
                            f"{float(s['exp(coef) upper 95%']):.2f}]  "
                            f"p = {float(s['p']):.3g}")
                        results.append(dict(model=f"survival {lab}", n=int(len(d)),
                                            events=ev_n,
                                            beta=float(s["exp(coef)"]),
                                            lo=float(s["exp(coef) lower 95%"]),
                                            hi=float(s["exp(coef) upper 95%"]),
                                            p=float(s["p"]), note="Cox HR per 1 unit"))
                    except Exception as ex:
                        log(f"  {lab}: model failed ({ex})")
            log("")

    # ---- sensitivities ------------------------------------------------------
    if args.sensitivities:
        log("=" * 72)
        log("SENSITIVITY ANALYSES - secondary, the contract is untouched")
        log("=" * 72)
        log("  These do not replace the locked result. They show how much of it")
        log("  rests on choices that could reasonably have gone another way.")
        log("")

        log("  (a) MDM2 moved from canonical to metabolic.")
        log("      Jiang et al. report MDM2 as RETAINED in the 3KR mutant, so")
        log("      the contract places it in the arm the mouse contradicts.")
        can2 = {k: v for k, v in sets["canonical"]["genes"].items() if k != "MDM2"}
        met2 = dict(sets["metabolic"]["genes"])
        if "MDM2" in sets["canonical"]["genes"]:
            met2["MDM2"] = sets["canonical"]["genes"]["MDM2"]
            c2, _, _ = score_set(expr, can2, aliases, log, "canonical_noMDM2")
            m2, _, _ = score_set(expr, met2, aliases, log, "metabolic_plusMDM2")
            d2 = df.copy()
            d2["canonical"], d2["metabolic"] = c2.reindex(d2.index), m2.reindex(d2.index)
            d2["contrast"] = d2["canonical"] - d2["metabolic"]
            for r in run_block(d2, "IDH", covars, log, "sens(a) MDM2 moved"):
                r["sensitivity"] = "MDM2 moved to metabolic"
                results.append(r)
        else:
            log("      MDM2 is not in the canonical set - nothing to move.")
        log("")

        log("  (b) SLC7A11 NOT sign-flipped.")
        log("      The flip is biologically right (p53 represses SLC7A11) but")
        log("      SLC7A11 falls sharply in IDH-mutant tumours, so flipping")
        log("      converts a large fall into a large positive contribution.")
        log("      If the contrast depends on this one gene, say so.")
        met3 = {k: (1 if k == "SLC7A11" else v)
                for k, v in sets["metabolic"]["genes"].items()}
        m3, _, _ = score_set(expr, met3, aliases, log, "metabolic_noflip")
        d3 = df.copy()
        d3["metabolic"] = m3.reindex(d3.index)
        d3["contrast"] = d3["canonical"] - d3["metabolic"]
        for r in run_block(d3, "IDH", covars, log, "sens(b) no SLC7A11 flip"):
            r["sensitivity"] = "SLC7A11 not flipped"
            results.append(r)
        log("")

        log("  (c) grade dropped from the model.")
        log("      Grade is nearly collinear with IDH here and is partly a")
        log("      CONSEQUENCE of IDH status, so adjusting for it may remove")
        log("      part of the effect being measured.")
        for r in run_block(df, "IDH", [c for c in covars if c != "grade"],
                           log, "sens(c) no grade"):
            r["sensitivity"] = "grade dropped"
            results.append(r)
        log("")

    # ---- per-gene reference ---------------------------------------------
    log("=" * 72)
    log("PER-GENE REFERENCE - every contract gene on its own")
    log("=" * 72)
    log("  Module averages hide genes moving in opposite directions. Signs are")
    log("  NOT applied here: these are raw IDH effects on expression.")
    log("")
    per = []
    for sname in ("canonical", "metabolic"):
        for g in sets[sname]["genes"]:
            name = g.upper() if g.upper() in expr.index else next(
                (a.upper() for a in aliases.get(g, []) if a.upper() in expr.index), None)
            if name is None:
                log(f"  {g:<10} not in the matrix")
                continue
            z = zscore_rows(expr.loc[[name]]).iloc[0]
            d = df.copy()
            d["_g"] = z.reindex(d.index)
            r = ols(d, "_g", "IDH", covars, log, f"{g} ({sname})", show=False)
            star = " *" if name != g.upper() else ""
            log(f"  {g:<10} [{sname[:4]}]{star}  {r['beta']:+.3f} "
                f"[{r['lo']:+.3f}, {r['hi']:+.3f}]  p = {r['p']:.3g}")
            r.update(gene=g, matched_as=name, set=sname)
            per.append(r)
    log("")

    pd.DataFrame(results).to_csv(out / "tcga_v2_results.csv", index=False)
    pd.DataFrame(per).to_csv(out / "tcga_v2_per_gene.csv", index=False)

    # ---- headline ---------------------------------------------------------
    main_rows = {r["outcome"]: r for r in results
                 if r.get("model", "").startswith("main")}
    log("=" * 72)
    log("HEADLINE - what to send your partner")
    log("=" * 72)
    log(f"  contract hash              : {chash}")
    log(f"  n (TP53-wild-type)         : {len(df)}")
    log(f"  IDH-mutant tumours         : {n_idh}")
    for k, lab in (("canonical", "canonical effect"),
                   ("metabolic", "metabolic effect"),
                   ("contrast", "CONTRAST (selectivity)")):
        if k in main_rows and np.isfinite(main_rows[k]["beta"]):
            r = main_rows[k]
            log(f"  {lab:<27}: {r['beta']:+.3f} "
                f"[{r['lo']:+.3f}, {r['hi']:+.3f}]  p = {r['p']:.3g}  (n={r['n']})")
    log("=" * 72)
    log("")
    log(f"results : {(out / 'tcga_v2_results.csv').resolve()}")
    log(f"per-gene: {(out / 'tcga_v2_per_gene.csv').resolve()}")
    log.save(out / "tcga_v2_log.txt")
    print(f"\nWritten to {out.resolve()}/")
    return 0


if __name__ == "__main__":
    sys.exit(main())
