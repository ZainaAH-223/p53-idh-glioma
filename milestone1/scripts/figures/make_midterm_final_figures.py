"""Final midterm figures (template colours, white background).
  matrices/figures/prelim_tcga.png        slide 7  (needs matrices/selectivity_versions.csv)
  matrices/figures/cptac_white.png        slide 8  (recolours midterm_B_histone_vs_canonical.png)
  matrices/figures/r1_both_arms_lower.png backup  (needs tp53wt_scores_for_fig.csv)
  matrices/figures/r2_selectivity_depends.png backup (needs per_gene_prespecified.csv)
Run from milestone1/: python3 scripts/figures/make_midterm_final_figures.py"""
import pandas as pd, numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from PIL import Image
M="matrices/"; F="matrices/figures/"
OR,TE,INK,MUT,GRID="#EB5600","#1A9988","#1C3678","#595959","#E3E6E8"
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":11,"axes.edgecolor":MUT,"axes.labelcolor":"#1A1A1A","xtick.color":MUT,"ytick.color":"#1A1A1A","axes.facecolor":"white","figure.facecolor":"white","axes.spines.top":False,"axes.spines.right":False})
def fp(p): return f"{p:.2f}" if p>=.01 else f"{p:.0e}".replace("e-0","e-")
V=pd.read_csv(M+"selectivity_versions.csv"); r=V.iloc[0]
# ---- slide 7
fig,(a,b)=plt.subplots(1,2,figsize=(10.6,3.9),gridspec_kw={"width_ratios":[1,1.25],"wspace":.75})
for y,k,c in [(1,"c",OR),(0,"m",TE)]:
    a.plot([r[k+"_lo"],r[k+"_hi"]],[y,y],color=c,lw=3,solid_capstyle="round"); a.scatter(r[k+"_b"],y,s=110,color=c,zorder=3,edgecolor="white",lw=2)
    a.text(r[k+"_b"],y+.2,f"{r[k+'_b']:+.2f}".replace("-","−")+f"  (p = {fp(r[k+'_p'])})",ha="center",fontsize=11)
a.scatter(-.40,1,marker="D",s=60,facecolor="white",edgecolor=OR,lw=2,zorder=4); a.text(-.40,.72,"Asma's run: −0.40",ha="center",fontsize=9.5,color=MUT)
a.axvline(0,color=MUT,lw=1); a.set_yticks([1,0],["Canonical\n(6 genes)","Metabolic\n(5 genes)"]); a.set_ylim(-.5,1.55); a.set_xlim(-.8,.15)
a.set_xlabel("IDH-mutant effect (z, 95% CI)"); a.grid(axis="x",color=GRID); a.set_axisbelow(True)
a.set_title("A  Both arms are lower",loc="left",fontweight="bold",fontsize=12)
labs=["Pre-specified genes","SLC7A11 sign corrected*","Broad metabolic set (11)*","3KR-validated genes only*"]
for i,(l,(_,q)) in enumerate(zip(labs,V.iterrows())):
    y=3-i; c=INK if i==0 else "#8A8A8A"
    b.plot([q.con_lo,q.con_hi],[y,y],color=c,lw=3,solid_capstyle="round"); b.scatter(q.con_b,y,s=100,color=c,zorder=3,edgecolor="white",lw=2)
    b.text(.34,y,f"{q.con_b:+.2f}".replace("-","−")+f"   p = {fp(q.con_p)}",va="center",fontsize=10.5,fontweight="bold" if i==0 else "normal")
b.set_yticks([3,2,1,0],labs,fontsize=10.5); b.axvline(0,color=MUT,lw=1); b.set_xlim(-.6,.75); b.set_xticks([-.5,-.25,0,.25]); b.set_ylim(-.5,3.6)
b.set_xlabel("interaction: canonical minus metabolic"); b.grid(axis="x",color=GRID); b.set_axisbelow(True)
b.set_title("B  Is the canonical drop bigger?",loc="left",fontweight="bold",fontsize=12); b.text(-.58,-.45,"← selective",fontsize=9,color=MUT)
fig.subplots_adjust(left=.12,right=.97,top=.88,bottom=.17); fig.savefig(F+"prelim_tcga.png",dpi=220); plt.close()
# ---- slide 8 (white background version of the CPTAC scatter)
im=np.array(Image.open(F+"midterm_B_histone_vs_canonical.png").convert("RGB")).astype(int)
m=(abs(im[...,0]-0xF6)<6)&(abs(im[...,1]-0xF4)<6)&(abs(im[...,2]-0xEF)<6); im[m]=255
Image.fromarray(im.astype("uint8")).save(F+"cptac_white.png")
# ---- backup figures
S=pd.read_csv(M+"tp53wt_scores_for_fig.csv",index_col=0); G=pd.read_csv(M+"per_gene_prespecified.csv")
fig,(a,b)=plt.subplots(1,2,figsize=(10.4,4.3),gridspec_kw={"width_ratios":[1.15,1]}); rng=np.random.default_rng(1)
pos=[0,1,2.6,3.6]; data=[S.canonical[S.IDH==0],S.canonical[S.IDH==1],S.metabolic[S.IDH==0],S.metabolic[S.IDH==1]]
for p,d,c in zip(pos,data,["#9AA5B1",OR,"#9AA5B1",TE]):
    a.scatter(p+rng.uniform(-.18,.18,len(d)),d,s=8,color=c,alpha=.35,lw=0)
    a.boxplot([d],positions=[p],widths=.5,showfliers=False,patch_artist=True,boxprops=dict(facecolor="none",edgecolor=INK,lw=1.4),medianprops=dict(color=INK,lw=2.2),whiskerprops=dict(color=INK),capprops=dict(color=INK))
a.set_xticks(pos,[f"IDH-wt\nn={int((S.IDH==0).sum())}",f"IDH-mut\nn={int((S.IDH==1).sum())}"]*2); a.set_ylabel("module score (z)")
for y,k,c in [(1,"c",OR),(0,"m",TE)]:
    b.plot([r[k+"_lo"],r[k+"_hi"]],[y,y],color=c,lw=2.5); b.scatter(r[k+"_b"],y,s=90,color=c,zorder=3)
b.axvline(0,color=MUT,lw=1); b.set_yticks([1,0],["Canonical","Metabolic"]); b.set_xlabel("adjusted IDH-mutant effect (z, 95% CI)")
fig.tight_layout(); fig.savefig(F+"r1_both_arms_lower.png",dpi=220); plt.close()
fig,ax=plt.subplots(figsize=(5.5,4.4)); G=G.iloc[::-1]
for i,(_,q) in enumerate(G.iterrows()):
    c=OR if q.arm=="canonical" else TE; ax.plot([q.lo,q.hi],[i,i],color=c,lw=2.2); ax.scatter(q.b,i,s=60,color=c,zorder=3)
ax.set_yticks(range(len(G)),G.gene.replace({"C12orf5":"TIGAR"})); ax.axvline(0,color=MUT,lw=1); ax.set_xlabel("IDH-mutant effect per gene (z, 95% CI)")
fig.tight_layout(); fig.savefig(F+"r2_per_gene.png",dpi=220); print("figures written")
