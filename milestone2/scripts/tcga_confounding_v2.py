"""[v2: SLC7A11 sign-flipped per contract v2] Two confounding checks for the TCGA IDH effect (TP53-wild-type). Run from milestone1/.
(1) WHO-2021-like surrogate: oligodendroglioma-like = IDH-mut + CIC/FUBP1-mut + ATRX-wt (no arm-level 1p/19q available).
(2) Adjustment for immune/EMT/inflammation/hypoxia Hallmark programmes (own module genes removed from the sets).
Milestone 2 context; not on the midterm slides. Writes ../milestone2/results/tcga_v2_confounding_checks.csv"""
import glob, pandas as pd, statsmodels.formula.api as smf
R=pd.read_csv(glob.glob("data/raw/tcga_gbmlgg/*RSEM_log2*")[0],sep="\t",index_col=0)
M=pd.read_csv(glob.glob("data/raw/tcga_gbmlgg/*MutSig2CV*")[0],sep="\t",index_col=0)
D=pd.read_csv("matrices/tcga_p53_idh_table_with_clinical.csv",index_col=0);ids=[i for i in D.index if i in R.columns];D=D.loc[ids];R=R[ids]
for g in ["ATRX","CIC","FUBP1"]: D[g]=M.loc[g].reindex(D.index).fillna(0).astype(float)>0
def z(g): v=R.loc[g].astype(float);return (v-v.mean())/v.std()
def sc(gs,flip=()): return pd.concat([(-z(g) if g in flip else z(g)) for g in gs if g in R.index and R.loc[g].std()>0],axis=1).mean(axis=1)
CAN=["CDKN1A","MDM2","BAX","BBC3","PMAIP1","GADD45A"];M5=["SLC7A11","C12orf5","GLS2","SESN1","SESN2"]
D["can"]=sc(CAN);D["met"]=sc(M5,flip=("SLC7A11",));D["pro"]=sc(["MKI67","PCNA","TOP2A","MCM2","MCM3","MCM7","RRM2","TYMS","CCNB1"]);D["neu"]=sc(["SNAP25","SYT1","NEFL","NEFM","SYN1","GAD1","SLC17A7"])
D["oligo"]=(D.idh&(D.CIC|D.FUBP1)&~D.ATRX&~D.tp53).astype(int)
gmt={l.split("\t")[0]:l.rstrip("\n").split("\t")[2:] for l in open("resources/h.all.v7.0.symbols.gmt")}
excl=set(CAN+M5+["TIGAR"])
for k,s in [("ifng","HALLMARK_INTERFERON_GAMMA_RESPONSE"),("emt","HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION"),("infl","HALLMARK_INFLAMMATORY_RESPONSE"),("hyp","HALLMARK_HYPOXIA")]:
    D[k]=sc([g for g in gmt[s] if g not in excl])
D["IDH"]=D.idh.astype(int);D["con"]=D.can-D.met
wt=D[~D.tp53].dropna(subset=["age","male"]);base="IDH + gbm + age + male + pro + neu";rows=[]
for lab,data,extra in [("base",wt,""),("+ oligo-like covariate",wt," + oligo"),("oligo-like vs IDH-wt only",wt[(wt.oligo==1)|(wt.IDH==0)],""),
                       ("non-oligo IDH-mut vs IDH-wt",wt[wt.oligo==0],""),("+ immune/EMT/inflammation/hypoxia",wt," + ifng + emt + infl + hyp")]:
    for y in ["can","met","con"]:
        f=smf.ols(f"{y} ~ {base}{extra}",data=data).fit(cov_type="HC3");rows.append((lab,y,len(data),f.params.IDH,f.pvalues.IDH))
T=pd.DataFrame(rows,columns=["model","outcome","n","IDH_effect","p"]);T.to_csv("../milestone2/results/tcga_v2_confounding_checks.csv",index=False);print(T.round(3).to_string(index=False))
