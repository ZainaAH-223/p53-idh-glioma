"""CPTAC GBM mediation (contract v2): does histone acetylation carry the IDH -> canonical p53 link?
Run from milestone2/:  python3 scripts/cptac_mediation_v2.py
Exposure: IDH mutation (CPTAC multi-omic subtype label, 6 tumours, all 2-HG-high) and, separately, 2-HG level (log scale).
Mediator: histone acetylation index (mean z of histone acetyl sites, PDC TMT11).
Outcome: canonical p53 score from the locked v2 gene list.
Covariates: TP53 mutation, proliferation. Indirect effect a*b with 5,000 bootstrap resamples (percentile CI).
n = 6 IDH-mutant tumours: report direction and interval only."""
import json, hashlib, numpy as np, pandas as pd, statsmodels.formula.api as smf
M1 = "../milestone1/"
GS = json.load(open("gene_sets_v2.json"))
print("CONTRACT HASH:", hashlib.sha256(json.dumps(GS, indent=2, sort_keys=True).encode()).hexdigest()[:12])
C = pd.read_csv(M1 + "matrices/p53_proxy_case_table_with_composition.csv", index_col=0)
X = pd.read_csv(M1 + "matrices/cptac_matched_sample_feature_matrix.csv", index_col="case_id",
                usecols=["case_id", "metabolite:2-hydroxyglutaric acid"]).reindex(C.index)
rna = pd.read_csv(M1 + "data/raw/cptac_gbm_extra/HS_CPTAC_GBM_rnaseq_fpkm_uq_log2.cct", sep="\t", index_col=0)
def score(setname):
    parts = []
    for g, s in GS["sets"][setname]["genes"].items():
        hit = g if g in rna.index else next((a for a in GS["gene_aliases"].get(g, []) if a in rna.index), None)
        if hit is None: continue
        v = rna.loc[hit].reindex(C.index).astype(float); parts.append(s * (v - v.mean()) / v.std())
    return pd.concat(parts, axis=1).mean(axis=1)
D = pd.DataFrame({"can": score("canonical"), "met": score("metabolic"), "hac": C.hist_idx,
                  "idh": C.idh_mut.astype(float), "tp53": C.tp53_mut.astype(float), "pro": C.prolif,
                  "immune": C.immune, "vascular": C.vascular, "brain": C.normal_brain,
                  "twohg": X["metabolite:2-hydroxyglutaric acid"]}).dropna(subset=["can", "hac", "idh", "tp53", "pro"])
D["con"] = D.can - D.met
z = lambda s: (s - s.mean()) / s.std()
D["hac"] = z(D["hac"]); D["twohg_z"] = z(D.twohg)
print(f"n = {len(D)} tumours | IDH-mutant {int(D.idh.sum())} | TP53-mutant {int(D.tp53.sum())}")
print(f"IDH-mut vs wt, histone index (z): {D['hac'][D.idh==1].mean():+.2f} vs {D['hac'][D.idh==0].mean():+.2f}")

rng = np.random.default_rng(7)
def mediation(df, x, y, cov, label, B=5000):
    fa = f"hac ~ {x}" + "".join(f" + {c}" for c in cov)
    fb = f"{y} ~ hac + {x}" + "".join(f" + {c}" for c in cov)
    fc = f"{y} ~ {x}" + "".join(f" + {c}" for c in cov)
    a = smf.ols(fa, df).fit(cov_type="HC3"); b = smf.ols(fb, df).fit(cov_type="HC3"); c = smf.ols(fc, df).fit(cov_type="HC3")
    ind = a.params[x] * b.params["hac"]
    boots = []
    idx = np.arange(len(df))
    for _ in range(B):
        s = df.iloc[rng.choice(idx, len(idx), replace=True)]
        if s[x].nunique() < 2: continue
        try: boots.append(smf.ols(fa, s).fit().params[x] * smf.ols(fb, s).fit().params["hac"])
        except Exception: pass
    lo, hi = np.percentile(boots, [2.5, 97.5])
    return dict(model=label, n=len(df), a_X_to_hist=a.params[x], p_a=a.pvalues[x], b_hist_to_Y=b.params["hac"], p_b=b.pvalues["hac"],
                total_c=c.params[x], p_total=c.pvalues[x], direct_c_prime=b.params[x], p_direct=b.pvalues[x],
                indirect_ab=ind, ab_ci_lo=lo, ab_ci_hi=hi, boots=len(boots))
rows = [
    mediation(D, "idh", "can", ["tp53", "pro"], "IDH -> histone acetylation -> canonical"),
    mediation(D.dropna(subset=["twohg_z"]), "twohg_z", "can", ["tp53", "pro"], "2-HG -> histone acetylation -> canonical"),
    mediation(D, "idh", "con", ["tp53", "pro"], "IDH -> histone acetylation -> contrast (can - met)"),
    mediation(D.dropna(subset=["immune"]), "idh", "can", ["tp53", "pro", "immune", "vascular", "brain"], "IDH -> hist -> canonical, + tissue composition"),
]
R = pd.DataFrame(rows)
pd.set_option("display.width", 250); print(R.round(3).to_string(index=False))
R.to_csv("results/cptac_v2_mediation.csv", index=False)
