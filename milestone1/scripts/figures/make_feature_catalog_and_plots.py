"""Feature catalog (is acetyl-CoA measured?) + proxy scatter plots. Run from milestone1/."""
import pandas as pd, numpy as np, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy import stats
X=pd.read_csv("matrices/cptac_matched_sample_feature_matrix.csv",index_col="case_id")
met=[c[11:] for c in X.columns if c.startswith("metabolite:")]
keys=["acetyl","coa","coenzyme","acetate","citr","pyruv","lactate","carnitine","malate","succin","fumar","glutam","2-hydroxyglut","phosphoglycer","nad"]
rows=[(k,[m for m in met if k in m.lower()]) for k in keys]
with open("matrices/metabolite_feature_catalog.md","w") as f:
    f.write(f"# Metabolite feature catalog\n\n{len(met)} metabolites in the matched matrix; {sum(m.startswith('Unknown') for m in met)} are 'Unknown NNN'.\n\n")
    f.write("Acetyl-CoA / CoA measured? "+("YES" if any("coa" in m.lower() or "coenzyme" in m.lower() for m in met) else "NO")+"\n\n| search term | metabolites matched |\n|---|---|\n")
    for k,v in rows:f.write(f"| {k} | {', '.join(v) if v else '-'} |\n")
    f.write("\nAll named metabolites:\n\n"+", ".join(sorted(m for m in met if not m.startswith('Unknown')))+"\n")
print(open("matrices/metabolite_feature_catalog.md").read()[:2500])
D=pd.read_csv("matrices/p53_proxy_case_table_with_composition.csv",index_col=0)
fig,ax=plt.subplots(1,3,figsize=(15,4.6))
for a,(x,y,xl,yl) in zip(ax,[("pg3","hist_idx","3-phosphoglycerate","Histone acetylation index"),("pg3","p53_score","3-phosphoglycerate","p53-output score"),("hist_idx","p53_score","Histone acetylation index","p53-output score")]):
    d=D[[x,y,"tp53_mut","idh_mut"]].dropna();r,p=stats.spearmanr(d[x],d[y])
    a.scatter(d[x][~d.tp53_mut],d[y][~d.tp53_mut],c="#4c78a8",s=28,label="TP53 wt")
    a.scatter(d[x][d.tp53_mut],d[y][d.tp53_mut],c="#e45756",s=34,label="TP53 mut")
    a.scatter(d[x][d.idh_mut],d[y][d.idh_mut],facecolors="none",edgecolors="k",s=90,label="IDH mut")
    a.set_xlabel(xl);a.set_ylabel(yl);a.set_title(f"rho={r:+.2f}, p={p:.2g}, n={len(d)}")
ax[0].legend(frameon=False,fontsize=8)
plt.tight_layout();plt.savefig("matrices/p53_proxy_scatterplots.png",dpi=150)
