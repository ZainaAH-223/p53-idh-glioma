"""Midterm deck figures: (A) IDH effect on canonical p53 targets in CPTAC and TCGA; (B) CPTAC histone acetylation vs canonical score. Run from milestone1/."""
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy import stats
BG="#F6F4EF";INK="#1B2A41";MUTED="#5B6676";WT="#2A6FB5";MUT="#D9772B"
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":13,"axes.edgecolor":MUTED,"axes.labelcolor":INK,"xtick.color":MUTED,"ytick.color":MUTED,"axes.spines.top":False,"axes.spines.right":False})
C=pd.read_csv("matrices/p53_proxy_case_table_with_modules.csv",index_col=0);T=pd.read_csv("matrices/tcga_p53_idh_table_with_clinical.csv",index_col=0)
T=T[T.gbm==0]  # LGG only, so grade does not drive the contrast
rng=np.random.default_rng(1)
fig,axes=plt.subplots(1,2,figsize=(10,4.4),facecolor=BG,sharey=False)
for ax,(name,wt,mut) in zip(axes,[("CPTAC GBM",C.mod_canon[C.idh_mut==0],C.mod_canon[C.idh_mut==1]),("TCGA lower-grade glioma",T.mod_canon[~T.idh],T.mod_canon[T.idh])]):
    ax.set_facecolor(BG)
    for i,(v,col) in enumerate([(wt.dropna(),WT),(mut.dropna(),MUT)]):
        ax.scatter(i+rng.uniform(-0.18,0.18,len(v)),v,s=14 if len(v)>100 else 30,color=col,alpha=0.45 if len(v)>100 else 0.8,edgecolor="none")
        ax.plot([i-0.28,i+0.28],[v.median()]*2,color=INK,lw=2.5,solid_capstyle="round")
    p=stats.mannwhitneyu(wt.dropna(),mut.dropna())[1]
    ax.set_xticks([0,1]);ax.set_xticklabels([f"IDH wild-type\nn={wt.notna().sum()}",f"IDH-mutant\nn={mut.notna().sum()}"],color=INK)
    ax.set_title(f"{name}\nmedian diff {mut.median()-wt.median():+.2f}, p = {p:.1g}",fontsize=13,color=INK,loc="left")
    ax.grid(axis="y",color="#E3E0D8",lw=0.8);ax.set_axisbelow(True)
axes[0].set_ylabel("Canonical p53-target score (z)")
fig.tight_layout();fig.savefig("matrices/figures/midterm_A_idh_canonical.png",dpi=200,facecolor=BG);plt.close()
fig,ax=plt.subplots(figsize=(6.2,4.6),facecolor=BG);ax.set_facecolor(BG)
for m,col,lab in [(0,WT,"IDH wild-type"),(1,MUT,"IDH-mutant")]:
    d=C[C.idh_mut==m];ax.scatter(d.hist_idx,d.mod_canon,s=42,color=col,edgecolor=BG,lw=1.5,label=f"{lab} (n={len(d)})")
d=C.dropna(subset=["hist_idx","mod_canon"]);b=np.polyfit(d.hist_idx,d.mod_canon,1);xs=np.linspace(d.hist_idx.min(),d.hist_idx.max(),50);ax.plot(xs,np.polyval(b,xs),color=INK,lw=2)
r,p=stats.spearmanr(d.hist_idx,d.mod_canon);w=C[C.idh_mut==0];rw,pw=stats.spearmanr(w.hist_idx,w.mod_canon)
ax.set_title(f"CPTAC GBM: rho = {r:+.2f} (all), {rw:+.2f} (IDH wild-type only)",fontsize=13,color=INK,loc="left")
ax.set_xlabel("Histone acetylation index (mean z, 319 sites)");ax.set_ylabel("Canonical p53-target score (z)")
ax.legend(frameon=False,fontsize=12,loc="upper right");ax.grid(color="#E3E0D8",lw=0.8);ax.set_axisbelow(True)
fig.tight_layout();fig.savefig("matrices/figures/midterm_B_histone_vs_canonical.png",dpi=200,facecolor=BG)
print("ok")
