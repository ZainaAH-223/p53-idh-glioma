"""Midterm feasibility figure: (A) CPTAC 2-HG by IDH; (B) canonical score by TP53 status in CPTAC and TCGA. Run from milestone1/."""
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy import stats
BG="#F6F4EF";INK="#1B2A41";MUTED="#5B6676";WT="#2A6FB5";MUT="#D9772B";GRID="#E3E0D8"
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":13,"axes.edgecolor":MUTED,"axes.labelcolor":INK,"xtick.color":MUTED,"ytick.color":MUTED,"axes.spines.top":False,"axes.spines.right":False})
C=pd.read_csv("matrices/p53_proxy_case_table_with_modules.csv",index_col=0)
X=pd.read_csv("matrices/cptac_matched_sample_feature_matrix.csv",index_col="case_id",usecols=["case_id","metabolite:2-hydroxyglutaric acid"])
C["twohg"]=X["metabolite:2-hydroxyglutaric acid"].reindex(C.index)
T=pd.read_csv("matrices/tcga_p53_idh_table_with_clinical.csv",index_col=0)
rng=np.random.default_rng(1)
def strip(ax,x,v,col,big):
    v=v.dropna();ax.scatter(x+rng.uniform(-0.16,0.16,len(v)),v,s=11 if big else 30,color=col,alpha=0.45 if big else 0.85,edgecolor="none")
    ax.plot([x-0.24,x+0.24],[v.median()]*2,color=INK,lw=2.5,solid_capstyle="round");return v
fig,axes=plt.subplots(1,3,figsize=(13,4.6),facecolor=BG)
for ax,(title,ylab,a,b,la,lb) in zip(axes,[
  ("CPTAC: IDH labels check","2-HG level (metabolome, log scale)",C.twohg[C.idh_mut==0],C.twohg[C.idh_mut==1],"IDH wild-type","IDH-mutant"),
  ("CPTAC: p53 score check","Canonical p53 score (z)",C.mod_canon[C.tp53_mut==0],C.mod_canon[C.tp53_mut==1],"TP53 wild-type","TP53-mutant"),
  ("TCGA: p53 score check","Canonical p53 score (z)",T.mod_canon[~T.tp53],T.mod_canon[T.tp53],"TP53 wild-type","TP53-mutant")]):
    ax.set_facecolor(BG);big=len(a)>100
    va=strip(ax,0,a,WT,big);vb=strip(ax,1,b,MUT,big);p=stats.mannwhitneyu(va,vb)[1]
    ax.set_xticks([0,1]);ax.set_xticklabels([f"{la}\nn={len(va)}",f"{lb}\nn={len(vb)}"],color=INK)
    ax.set_title(f"{title}\ndiff {vb.median()-va.median():+.2f}, p = {p:.1g}",fontsize=13,color=INK,loc="left");ax.set_ylabel(ylab)
    ax.grid(axis="y",color=GRID,lw=0.8);ax.set_axisbelow(True)
fig.tight_layout();fig.savefig("matrices/figures/midterm_C_feasibility.png",dpi=200,facecolor=BG);print("ok")
