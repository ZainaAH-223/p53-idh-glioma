"""Genome-wide IDH effect (TCGA, TP53-wt, same adjusted OLS + HC3 as Track B v1.1) -> preranked GSEA.
Run from milestone1/: python3 scripts/tcga/analyze_gsea_idh_tp53wt.py  (writes to matrices/)
Gene sets: resources/h.all.v7.0.symbols.gmt (MSigDB Hallmark v7.0, copied from the GSEApy test data). Seed 7, 5000 permutations."""
import sys, numpy as np, pandas as pd, gseapy as gp
import glob
rsem = sys.argv[1] if len(sys.argv)>1 else glob.glob("data/raw/tcga_gbmlgg/*RSEM_log2*")[0]
table = sys.argv[2] if len(sys.argv)>2 else "matrices/tcga_p53_idh_table_with_clinical.csv"
out = sys.argv[3] if len(sys.argv)>3 else "matrices"
R = pd.read_csv(rsem, sep="\t", index_col=0)
D = pd.read_csv(table, index_col=0); ids = [i for i in D.index if i in R.columns]; D = D.loc[ids]
R = R[ids].apply(pd.to_numeric, errors="coerce")
def z(g): v = R.loc[g].astype(float); return (v - v.mean()) / v.std()
def sc(gs): return pd.concat([z(g) for g in gs if g in R.index], axis=1).mean(1)
D["pro"] = sc(["MKI67","PCNA","TOP2A","MCM2","MCM3","MCM7","RRM2","TYMS","CCNB1"])
D["neu"] = sc(["SNAP25","SYT1","NEFL","NEFM","SYN1","GAD1","SLC17A7"])
wt = D[~D.tp53.astype(bool)].dropna(subset=["age","male"]).copy()
print("TP53-wt n =", len(wt), "IDH-mut =", int(wt.idh.sum()))
X = np.column_stack([np.ones(len(wt)), wt.idh.astype(float), wt.gbm, wt.age, wt.male, wt.pro, wt.neu])
Y = R[wt.index].T.values                                   # samples x genes
keep = (np.nanstd(Y, 0) > 0.1) & (np.isnan(Y).sum(0) == 0) & (np.nanmean(Y, 0) > 1)   # expressed, non-constant
Y = Y[:, keep]; genes = R.index[keep]
Yz = (Y - Y.mean(0)) / Y.std(0, ddof=1)                    # z-score so effects are in SD units, like the modules
XtXi = np.linalg.inv(X.T @ X); A = XtXi @ X.T               # p x n
B = A @ Yz; E = Yz - X @ B
h = np.einsum("ij,ji->i", X, A)                             # leverages
a = A[1]                                                    # IDH row
var = ((a[:, None] ** 2) * (E ** 2) / (1 - h[:, None]) ** 2).sum(0)   # HC3
t = B[1] / np.sqrt(var)
res = pd.DataFrame({"gene": [g.split("|")[0] for g in genes], "beta": B[1], "t": t}).drop_duplicates("gene")
res = res[~res.gene.str.match(r"^\?|^$")].sort_values("t")
res.to_csv(f"{out}/genomewide_idh_effect_tp53wt.csv", index=False)
custom = {"P53_CANONICAL_PRESPEC": ["CDKN1A","MDM2","BAX","BBC3","PMAIP1","GADD45A"],
          "P53_METABOLIC_PRESPEC_INDUCED": ["TIGAR","C12orf5","GLS2","SESN1","SESN2"]}
gmt = gp.read_gmt("resources/h.all.v7.0.symbols.gmt"); gmt.update(custom)
rnk = res.set_index("gene")["t"]
pre = gp.prerank(rnk=rnk, gene_sets=gmt, min_size=1, max_size=1000, permutation_num=5000, seed=7, threads=1, outdir=None, verbose=False)
T = pre.res2d.copy(); T["NES"] = T["NES"].astype(float); T["FDR q-val"] = T["FDR q-val"].astype(float)
T = T.sort_values("NES"); T.to_csv(f"{out}/gsea_hallmark_idh_tp53wt.csv", index=False)
print(T[["Term","NES","NOM p-val","FDR q-val","Lead_genes"]].assign(Lead_genes=lambda d: d.Lead_genes.str.slice(0,60)).to_string(index=False))
