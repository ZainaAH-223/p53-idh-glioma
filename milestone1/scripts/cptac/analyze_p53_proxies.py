"""p53 proxies vs ME3 K181 / 3-phosphoglycerate in CPTAC GBM (75 matched cases).
Run from milestone1/: python3 analyze_p53_proxies.py"""
import pandas as pd, numpy as np, re
from scipy import stats
X=pd.read_csv("matrices/cptac_matched_sample_feature_matrix.csv",index_col="case_id")
rna=pd.read_csv("data/raw/cptac_gbm_extra/HS_CPTAC_GBM_rnaseq_fpkm_uq_log2.cct",sep="\t",index_col=0)
maf=pd.read_csv("data/raw/cptac_gbm_extra/somaticwrapper_all_cases_filtered.v4.0.20200430.maf.gz",sep="\t",comment="#",low_memory=False)
maf["case"]=maf.Tumor_Sample_Barcode.str.extract(r"^(C3[LN]-\d+)")
sub=pd.read_csv("matrices/all_subtypes.v5.1.tsv",sep="\t",index_col=0)
cases=list(X.index)
# --- features
me3=[c for c in X.columns if c.startswith("acetyl:ME3:") and c.endswith(":k181")][0]
pg="metabolite:3-phosphoglycerate"
hist=[c for c in X.columns if c.startswith("acetyl:") and re.match(r"acetyl:(H1|H2A|H2B|H3|H4|HIST|H2AZ|H2AX)",c)]
hist_idx=X[hist].apply(lambda s:(s-s.mean())/s.std()).mean(axis=1)  # mean z of histone sites (>=1 site observed)
hist_n=X[hist].notna().sum(axis=1)
TARGETS=["CDKN1A","MDM2","BAX","GADD45A","BBC3","PMAIP1","TP53I3","SESN1","ZMAT3","XPC","DDB2","FAS","TNFRSF10B","BTG2","RRM2B"]
tg=[g for g in TARGETS if g in rna.index]
R=rna.loc[tg,cases].T
p53_score=((R-R.mean())/R.std()).mean(axis=1)
tp53=set(maf[(maf.Hugo_Symbol=="TP53")&~maf.Variant_Classification.isin(["Silent","Intron","3'UTR","5'UTR","RNA","Splice_Region"])].case)
idh=set(maf[maf.Hugo_Symbol.isin(["IDH1","IDH2"])&maf.HGVSp_Short.fillna("").str.contains("R132|R172")].case)
D=pd.DataFrame({"me3_k181":X[me3],"pg3":X[pg],"hist_idx":hist_idx,"hist_nsites":hist_n,"p53_score":p53_score,
                "tp53_mut":[c in tp53 for c in cases],"idh_mut":[c in idh for c in cases]},index=cases)
D.to_csv("matrices/p53_proxy_case_table.csv")
def sp(a,b,d=D):
    ok=d[[a,b]].dropna(); r,p=stats.spearmanr(ok[a],ok[b]); return r,p,len(ok)
out=[]
print("histone sites:",len(hist),"| p53 targets used:",tg)
for a,b in [("pg3","hist_idx"),("me3_k181","hist_idx"),("pg3","p53_score"),("me3_k181","p53_score"),("hist_idx","p53_score")]:
    for label,d in [("all",D),("TP53-wt",D[~D.tp53_mut]),("TP53-mut",D[D.tp53_mut]),("IDH-wt(MAF)",D[~D.idh_mut])]:
        r,p,n=sp(a,b,d); out.append((a,b,label,n,r,p)); print(f"{a:9s} vs {b:9s} [{label:11s}] n={n:2d} rho={r:+.3f} p={p:.3g}")
pd.DataFrame(out,columns=["x","y","subset","n","rho","p"]).to_csv("matrices/p53_proxy_correlations.csv",index=False)
# disputed IDH cases
print(sub.loc[['C3L-02041','C3L-02708','C3N-00663'],[c for c in sub.columns if 'IDH' in c or c=='multiomic' or 'TP53' in c]].to_string())
# ME3-3PG excluding MAF-confirmed IDH (3) 
r,p,n=sp("me3_k181","pg3",D[~D.idh_mut]); print(f"ME3 K181 vs 3PG excl MAF IDH-mut: rho={r:.3f} n={n}")
r,p,n=sp("me3_k181","pg3",D[~D.tp53_mut]); print(f"ME3 K181 vs 3PG TP53-wt only: rho={r:.3f} n={n}")
print("TP53 mut n:",D.tp53_mut.sum(),"IDH mut n:",D.idh_mut.sum())
