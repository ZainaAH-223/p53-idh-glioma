"""GLASS replication of the TCGA IDH x p53-arm analysis, using the locked contract v2 gene lists.
Run from milestone2/:  python3 scripts/glass_replication.py
Inputs (data/raw/glass/, from synapse.org/glass, not redistributed): gene_tpm_matrix_all_samples.tsv,
clinical_cases.csv, clinical_surgeries.csv, analysis_rna_blocklist.csv; data/interim/glass_passgeno_tp53_idh.csv
(TP53/IDH non-silent calls extracted from variants.anno/passgeno by scripts/glass_extract_variants.py).
Design (identical to TCGA): primary tumours, TP53-wild-type, OLS + HC3:
    outcome ~ IDH + age + male + grade + proliferation + neuronal
TCGA-derived GLASS samples are dropped so the cohort is independent of the TCGA analysis."""
import json, hashlib, numpy as np, pandas as pd, statsmodels.formula.api as smf
G = "data/raw/glass/"
GS = json.load(open("gene_sets_v2.json"))
print("CONTRACT HASH:", hashlib.sha256(json.dumps(GS, indent=2, sort_keys=True).encode()).hexdigest()[:12])
ALIAS = {k: v for k, v in GS["gene_aliases"].items()}

# ---- expression: log2(TPM+1), primary tumours, not TCGA, not blocklisted
E = pd.read_csv(G + "gene_tpm_matrix_all_samples.tsv", sep="\t", index_col=0)
E = E[~E.index.duplicated()]
E.columns = [c.replace(".", "-") for c in E.columns]
bl = pd.read_csv(G + "analysis_rna_blocklist.csv")
for c in ["fingerprint_exclusion", "clinical_exclusion"]: bl[c] = bl[c].astype(str).str.strip()
blocked = set(bl.loc[(bl.fingerprint_exclusion == "block") | (bl.clinical_exclusion == "block"), "aliquot_barcode"])
cols = [c for c in E.columns if c.split("-")[3] == "TP" and not c.startswith("TCGA") and c not in blocked]
info = pd.DataFrame({"aliquot": cols, "sample_barcode": ["-".join(c.split("-")[:4]) for c in cols],
                     "case_barcode": ["-".join(c.split("-")[:3]) for c in cols]})
info = info.drop_duplicates("case_barcode").set_index("aliquot")
print(f"RNA aliquots {E.shape[1]} | primary, non-TCGA, not blocklisted, one per patient: {len(info)}")
X = np.log2(E[info.index].astype(float) + 1)

# ---- clinical
S = pd.read_csv(G + "clinical_surgeries.csv").drop_duplicates("sample_barcode").set_index("sample_barcode")
C = pd.read_csv(G + "clinical_cases.csv").set_index("case_barcode")
info["idh_status"] = S.idh_status.reindex(info.sample_barcode).values
info["subtype"] = S.idh_codel_subtype.reindex(info.sample_barcode).values
info["grade"] = S.grade.reindex(info.sample_barcode).map({"II": 2, "III": 3, "IV": 4}).values
info["age"] = C.case_age_diagnosis_years.reindex(info.case_barcode).values
info["male"] = (C.case_sex.reindex(info.case_barcode) == "male").astype(float).where(C.case_sex.reindex(info.case_barcode).notna()).values
info["os_mo"] = C.case_overall_survival_mo.reindex(info.case_barcode).values
info["dead"] = (C.case_vital_status.reindex(info.case_barcode) == "dead").astype(float).values

# ---- TP53 status (case level: any tumour DNA aliquot with a passing non-silent TP53 call)
V = pd.read_csv("data/interim/glass_passgeno_tp53_idh.csv", dtype=str)
V["sample_type"] = V.aliquot_barcode.str.split("-").str[3]
Vt = V[~V.sample_type.isin(["NB", "NM"])]
dna_cases = set(Vt.case_barcode)
tp53_mut = set(Vt.loc[(Vt.gene_symbol == "TP53") & (Vt.ssm2_pass_call == "1"), "case_barcode"])
idh_mut_dna = set(Vt.loc[(Vt.gene_symbol.isin(["IDH1", "IDH2"])) & (Vt.ssm2_pass_call == "1"), "case_barcode"])
info["tp53_known"] = info.case_barcode.isin(dna_cases)
info["tp53"] = info.case_barcode.isin(tp53_mut)
info["IDH"] = (info.idh_status == "IDHmut").astype(float).where(info.idh_status.notna())
k = info[info.tp53_known & info.IDH.notna()]
agree = ((k.IDH == 1) == k.case_barcode.isin(idh_mut_dna)).mean()
print(f"TP53 status known: {info.tp53_known.sum()} | clinical IDH vs DNA IDH call agreement: {agree:.0%}")

# ---- scores (z-score each gene across this cohort, times its sign, mean within set)
def score(setname):
    rows, used = [], []
    for g, sgn in GS["sets"][setname]["genes"].items():
        hit = g if g in X.index else next((a for a in ALIAS.get(g, []) if a in X.index), None)
        if hit is None or X.loc[hit].std() == 0: continue
        v = X.loc[hit]; rows.append(sgn * (v - v.mean()) / v.std()); used.append(hit)
    print(f"  {setname}: {len(used)}/{len(GS['sets'][setname]['genes'])} genes {used}")
    return pd.concat(rows, axis=1).mean(axis=1)
for s, col in [("canonical", "can"), ("metabolic", "met"), ("proliferation", "pro"), ("neuronal", "neu")]:
    info[col] = score(s)
info["con"] = info.can - info.met

# optional immune/microenvironment programmes (Hallmark), own module genes removed
gmt = {l.split("\t")[0]: l.rstrip("\n").split("\t")[2:] for l in open("../milestone1/resources/h.all.v7.0.symbols.gmt")}
excl = set(g for s in GS["sets"].values() for g in s["genes"]) | {"C12orf5"}
def hscore(name):
    gs = [g for g in gmt[name] if g not in excl and g in X.index and X.loc[g].std() > 0]
    return pd.concat([(X.loc[g] - X.loc[g].mean()) / X.loc[g].std() for g in gs], axis=1).mean(axis=1)
for kk, nm in [("ifng", "HALLMARK_INTERFERON_GAMMA_RESPONSE"), ("emt", "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION"),
               ("infl", "HALLMARK_INFLAMMATORY_RESPONSE"), ("hyp", "HALLMARK_HYPOXIA")]:
    info[kk] = hscore(nm)

# ---- validation: canonical score lower in TP53-mutant tumours?
kn = info[info.tp53_known]
from scipy import stats
d = kn.loc[kn.tp53, "can"].median() - kn.loc[~kn.tp53, "can"].median()
print(f"Validation: canonical score TP53-mut minus wt = {d:+.2f}, MWU p = {stats.mannwhitneyu(kn.loc[kn.tp53,'can'], kn.loc[~kn.tp53,'can'])[1]:.2g} (n mut {kn.tp53.sum()}, wt {(~kn.tp53).sum()})")

# ---- models
base = "IDH + age + male + grade + pro + neu"
wt = info[info.tp53_known & ~info.tp53].dropna(subset=["IDH", "age", "male", "grade"])
print(f"\nPRIMARY: TP53-wild-type primary tumours n = {len(wt)}, IDH-mutant = {int(wt.IDH.sum())}")
print("  subtypes:", wt.subtype.value_counts(dropna=False).to_dict())
rows = []
def fit(label, data, extra=""):
    for y in ["can", "met", "con"]:
        f = smf.ols(f"{y} ~ {base}{extra}", data=data).fit(cov_type="HC3")
        lo, hi = f.conf_int().loc["IDH"]
        rows.append((label, {"can": "canonical", "met": "metabolic", "con": "contrast (can - met)"}[y], len(data), int(data.IDH.sum()), f.params.IDH, lo, hi, f.pvalues.IDH))
fit("main (TP53-wt)", wt)
fit("+ immune/EMT/inflammation/hypoxia", wt, " + ifng + emt + infl + hyp")
fit("oligodendroglioma (IDHmut-codel) vs IDHwt", wt[wt.subtype.isin(["IDHmut-codel", "IDHwt"])])
nc = wt[wt.subtype.isin(["IDHmut-noncodel", "IDHwt"])]
if nc.IDH.sum() >= 5: fit("astrocytoma (IDHmut-noncodel) vs IDHwt", nc)
allk = info[info.tp53_known].dropna(subset=["IDH", "age", "male", "grade"]).assign(tp=lambda x: x.tp53.astype(int))
fit("all primaries, TP53 as covariate", allk, " + tp")
R = pd.DataFrame(rows, columns=["model", "outcome", "n", "n_IDHmut", "IDH_effect", "ci_lo", "ci_hi", "p"])
pd.set_option("display.width", 200); print(R.round(4).to_string(index=False))
R.to_csv("results/glass_v2_models.csv", index=False)
info.to_csv("results/glass_v2_scores.csv")
m = R[(R.model == "main (TP53-wt)")].set_index("outcome")
c = m.loc["contrast (can - met)"]
verdict = ("UNINTERPRETABLE" if wt.IDH.sum() < 5 else
           "PASS" if (m.loc["canonical", "p"] < .05 and m.loc["canonical", "IDH_effect"] < 0 and c.IDH_effect < 0 and c.p < .05 and abs(m.loc["canonical", "IDH_effect"]) >= .2) else
           "PARTIAL" if (m.loc["canonical", "p"] < .05 and m.loc["canonical", "IDH_effect"] < 0) else "FAIL")
print("\nVERDICT (same decision rule as TCGA):", verdict)
