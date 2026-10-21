"""Midterm figure A (v2): CPTAC canonical by IDH; TCGA TP53-wild-type LGG canonical vs metabolic by IDH (shows the selective loss). Run from milestone1/."""
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy import stats
BG="#F6F4EF";INK="#1B2A41";MUTED="#5B6676";WT="#2A6FB5";MUT="#D9772B";GRID="#E3E0D8"
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":13,"axes.edgecolor":MUTED,"axes.labelcolor":INK,"xtick.color":MUTED,"ytick.color":MUTED,"axes.spines.top":False,"axes.spines.right":False})
C=pd.read_csv("matrices/p53_proxy_case_table_with_modules.csv",index_col=0);T=pd.read_csv("matrices/tcga_p53_idh_table_with_clinical.csv",index_col=0)
T=T[(T.gbm==0)&(~T.tp53)]
rng=np.random.default_rng(1)
def strip(ax,x,v,col,big):
    ax.scatter(x+rng.uniform(-0.16,0.16,len(v)),v,s=12 if big else 30,color=col,alpha=0.45 if big else 0.85,edgecolor="none")
    ax.plot([x-0.24,x+0.24],[v.median()]*2,color=INK,lw=2.5,solid_capstyle="round")
fig,axes=plt.subplots(1,2,figsize=(11,4.6),facecolor=BG,gridspec_kw={"width_ratios":[1,1.7]})
ax=axes[0];ax.set_facecolor(BG)
w,m=C.mod_canon[C.idh_mut==0].dropna(),C.mod_canon[C.idh_mut==1].dropna()
strip(ax,0,w,WT,False);strip(ax,1,m,MUT,False)
ax.set_xticks([0,1]);ax.set_xticklabels([f"IDH wild-type\nn={len(w)}",f"IDH-mutant\nn={len(m)}"],color=INK)
ax.set_title(f"CPTAC GBM: canonical module\ndiff {m.median()-w.median():+.2f}, p = {stats.mannwhitneyu(w,m)[1]:.1g}",fontsize=13,color=INK,loc="left")
ax.set_ylabel("p53 module score (z)")
ax=axes[1];ax.set_facecolor(BG)
for j,(mod,lab) in enumerate([("mod_canon","Canonical"),("mod_metab","Metabolic")]):
    w,m=T[mod][~T.idh].dropna(),T[mod][T.idh].dropna();base=j*2.6
    strip(ax,base,w,WT,True);strip(ax,base+1,m,MUT,True)
    p=stats.mannwhitneyu(w,m)[1];ax.text(base+0.5,1.95,f"{lab}\ndiff {m.median()-w.median():+.2f}, p = {p:.1g}",ha="center",va="top",fontsize=12.5,color=INK)
ax.set_xticks([0,1,2.6,3.6]);ax.set_xticklabels([f"IDH wt\nn={(~T.idh).sum()}",f"IDH-mut\nn={T.idh.sum()}"]*2,color=INK);ax.set_ylim(-1.9,2.1)
ax.set_title("TCGA lower-grade glioma, TP53-wild-type only",fontsize=13,color=INK,loc="left")
for a in axes:a.grid(axis="y",color=GRID,lw=0.8);a.set_axisbelow(True)
fig.tight_layout();fig.savefig("matrices/figures/midterm_A2_selective_loss.png",dpi=200,facecolor=BG);print("ok")
