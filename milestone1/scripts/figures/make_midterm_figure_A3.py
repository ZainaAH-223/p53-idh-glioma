"""Midterm main-result figure v3: adjusted IDH effect on p53 modules (TCGA TP53-wt) under two metabolic gene sets, plus per-gene effects. Run from milestone1/."""
import glob, numpy as np, pandas as pd, statsmodels.formula.api as smf, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
BG="#F6F4EF";INK="#1B2A41";MUTED="#5B6676";CAN="#C2611C";MET="#2A6FB5";GRID="#E3E0D8"
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":13,"axes.edgecolor":MUTED,"axes.labelcolor":INK,"xtick.color":MUTED,"ytick.color":INK,"axes.spines.top":False,"axes.spines.right":False})
CANG=["CDKN1A","MDM2","BAX","BBC3","PMAIP1","GADD45A"];M5=["SLC7A11","C12orf5","GLS2","SESN1","SESN2"]
M11=["C12orf5","SCO2","GLS2","SESN1","SESN2","RRM2B","FDXR","TP53I3","PANK1","LPIN1","ALDH4A1"]
PROL=["MKI67","PCNA","TOP2A","MCM2","MCM3","MCM7","RRM2","TYMS","CCNB1"];NEU=["SNAP25","SYT1","RBFOX3","NEFL","NEFM","SYN1","GAD1","SLC17A7"]
R=pd.read_csv(glob.glob("data/raw/tcga_gbmlgg/*RSEM_log2*")[0],sep="\t",index_col=0)
D=pd.read_csv("matrices/tcga_p53_idh_table_with_clinical.csv",index_col=0);ids=[i for i in D.index if i in R.columns];D=D.loc[ids]
def z(g):g=[x for x in g if x in R.index];return R.loc[g,ids].astype(float).pipe(lambda Z:Z.sub(Z.mean(1),axis=0).div(Z.std(1),axis=0))
D["prolif_c"]=z(PROL).mean();D["neuronal"]=z(NEU).mean();D["IDH"]=D.idh.astype(int);d=D[~D.tp53].dropna(subset=["age","male"]).copy()
def eff(y):
    f=smf.ols("y ~ IDH + gbm + age + male + prolif_c + neuronal",data=d.assign(y=y.reindex(d.index))).fit(cov_type="HC3");lo,hi=f.conf_int().loc["IDH"];return f.params.IDH,lo,hi,f.pvalues.IDH
c=z(CANG).mean();m11=z(M11).mean();m5=z(M5).mean()
mods=[("Canonical (6 genes)",c,CAN),("Metabolic, broad set (11 genes)",m11,MET),("Metabolic, pre-specified (5 genes)",m5,MET)]
ints=[("canonical − broad",c-m11),("canonical − 3KR-retained",c-m5)]
genes=[(g,"canonical") for g in CANG]+[(g,"metabolic") for g in sorted(set(M5+M11),key=lambda x:x)]
fig=plt.figure(figsize=(13,5.2),facecolor=BG);gs=fig.add_gridspec(1,2,width_ratios=[1,1.05],wspace=0.55)
ax=fig.add_subplot(gs[0]);ax.set_facecolor(BG)
rows=[(lab,*eff(s),col) for lab,s,col in mods]
for i,(lab,b,lo,hi,p,col) in enumerate(rows[::-1]):
    ax.plot([lo,hi],[i,i],color=col,lw=3,solid_capstyle="round");ax.scatter([b],[i],s=90,color=col,zorder=3,edgecolor=BG,lw=1.5)
    ax.text(hi+0.05,i,f"{b:+.2f}",va="center",fontsize=12,color=INK)
ax.set_yticks(range(3));ax.set_yticklabels([r[0] for r in rows[::-1]],fontsize=12)
ax.axvline(0,color=INK,lw=1);ax.set_xlim(-0.8,0.35);ax.set_xlabel("Adjusted IDH-mutant effect (z, 95% CI)")
i1=eff(c-m11);i2=eff(c-m5)
ax.set_title(f"Module effects\ninteraction: broad {i1[0]:+.2f} (p={i1[3]:.0e}), pre-specified {i2[0]:+.2f} (p={i2[3]:.2f})",loc="left",fontsize=12.5,color=INK)
ax.grid(axis="x",color=GRID,lw=0.8);ax.set_axisbelow(True)
ax2=fig.add_subplot(gs[1]);ax2.set_facecolor(BG)
ge=[(g,m,*eff((R.loc[g,ids].astype(float)-R.loc[g,ids].astype(float).mean())/R.loc[g,ids].astype(float).std())) for g,m in genes if g in R.index]
ge=sorted(ge,key=lambda r:r[2])
for i,(g,m,b,lo,hi,p) in enumerate(ge):
    col=CAN if m=="canonical" else MET;ax2.plot([lo,hi],[i,i],color=col,lw=2,alpha=0.55);ax2.scatter([b],[i],s=42,color=col,zorder=3)
lab={"C12orf5":"TIGAR"};ax2.set_yticks(range(len(ge)));ax2.set_yticklabels([lab.get(r[0],r[0])+(" *" if r[0] in M5 else "") for r in ge],fontsize=10.5)
ax2.axvline(0,color=INK,lw=1);ax2.set_xlabel("Adjusted IDH-mutant effect per gene (z)")
ax2.set_title("Per gene (orange canonical, blue metabolic)\n* = pre-specified metabolic set",loc="left",fontsize=12.5,color=INK)
ax2.grid(axis="x",color=GRID,lw=0.8);ax2.set_axisbelow(True)
fig.text(0.01,-0.06,f"TCGA glioma, TP53-wild-type, n={len(d)} ({int(d.IDH.sum())} IDH-mutant); OLS adjusted for GBM vs LGG, age, sex, proliferation, neuronal content; HC3 robust SE",fontsize=10.5,color=MUTED)
fig.savefig("matrices/figures/midterm_A3_gene_set_sensitivity.png",dpi=200,facecolor=BG,bbox_inches="tight");print("ok",i1,i2)
