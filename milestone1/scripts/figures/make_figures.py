"""Key figures for the report/talk. Run from milestone1/ after the analysis scripts."""
import pandas as pd, numpy as np, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy import stats
plt.rcParams.update({"font.size":10,"axes.spines.top":False,"axes.spines.right":False})
BL,RD,GR="#4c78a8","#e45756","#8d8d8d"
X=pd.read_csv("matrices/cptac_matched_sample_feature_matrix.csv",index_col="case_id")
D=pd.read_csv("matrices/p53_proxy_case_table_with_composition.csv",index_col=0)
sub=pd.read_csv("matrices/all_subtypes.v5.1.tsv",sep="\t",index_col=0)
D["idh_mut"]=(sub.loc[D.index,"multiomic"]=="IDH mutant");D["twohg"]=X["metabolite:2-hydroxyglutaric acid"]
rng=np.random.default_rng(0)
def box(ax,groups,labels,colors,ylabel,title):
    for i,(g,c) in enumerate(zip(groups,colors)):
        g=g.dropna();ax.boxplot(g,positions=[i],widths=.5,showfliers=False,medianprops=dict(color="k"))
        ax.scatter(i+rng.uniform(-.15,.15,len(g)),g,s=18,c=c,alpha=.8,zorder=3)
    ax.set_xticks(range(len(groups)));ax.set_xticklabels(labels);ax.set_ylabel(ylabel);ax.set_title(title,fontsize=10)
# Fig 1: proxy validation
f,ax=plt.subplots(1,2,figsize=(9,4))
box(ax[0],[D.twohg[~D.idh_mut],D.twohg[D.idh_mut]],[f"IDH wt\n(n={(~D.idh_mut).sum()})",f"IDH mutant\n(n={D.idh_mut.sum()})"],[BL,RD],"2-hydroxyglutarate (metabolome scale)","IDH-mutant tumors: 2-HG jumps (q=1e-6)")
box(ax[1],[D.p53_score[~D.tp53_mut],D.p53_score[D.tp53_mut]],[f"TP53 wt\n(n={(~D.tp53_mut).sum()})",f"TP53 mutant\n(n={D.tp53_mut.sum()})"],[BL,RD],"p53-output score","TP53-mutant tumors: lower score (p=0.004)")
plt.tight_layout();plt.savefig("matrices/figures/fig1_proxy_validation.png",dpi=160);plt.close()
# Fig 2: ME3 vs 3PG with IDH/TP53 marks
d=D[["me3_k181","pg3","idh_mut","tp53_mut"]].dropna();r,p=stats.spearmanr(d.me3_k181,d.pg3)
f,ax=plt.subplots(figsize=(5.2,4.6))
ax.scatter(d.me3_k181[~d.tp53_mut],d.pg3[~d.tp53_mut],c=BL,s=32,label="TP53 wt");ax.scatter(d.me3_k181[d.tp53_mut],d.pg3[d.tp53_mut],c=RD,s=36,label="TP53 mut")
ax.scatter(d.me3_k181[d.idh_mut],d.pg3[d.idh_mut],facecolors="none",edgecolors="k",s=100,linewidths=1.4,label="IDH mutant")
b=np.polyfit(d.me3_k181,d.pg3,1);xs=np.linspace(d.me3_k181.min(),d.me3_k181.max(),50);ax.plot(xs,np.polyval(b,xs),c=GR,lw=1)
ax.set_xlabel("ME3 K181 acetylation (TMT log ratio)");ax.set_ylabel("3-phosphoglycerate");ax.set_title(f"Top metabolic link: rho={r:+.2f}, n={len(d)}, q=3.7e-5");ax.legend(frameon=False,fontsize=8)
plt.tight_layout();plt.savefig("matrices/figures/fig2_ME3_vs_3PG.png",dpi=160);plt.close()
# Fig 3: it does not reach p53
f,ax=plt.subplots(1,3,figsize=(13,4.1))
for a,(x,y,xl,yl) in zip(ax,[("pg3","hist_idx","3-phosphoglycerate","Histone acetylation index"),("pg3","p53_score","3-phosphoglycerate","p53-output score"),("hist_idx","p53_score","Histone acetylation index","p53-output score")]):
    d=D[[x,y,"tp53_mut"]].dropna();r,p=stats.spearmanr(d[x],d[y])
    a.scatter(d[x][~d.tp53_mut],d[y][~d.tp53_mut],c=BL,s=26,label="TP53 wt");a.scatter(d[x][d.tp53_mut],d[y][d.tp53_mut],c=RD,s=30,label="TP53 mut")
    b=np.polyfit(d[x],d[y],1);xs=np.linspace(d[x].min(),d[x].max(),50);a.plot(xs,np.polyval(b,xs),c=GR,lw=1);a.set_xlabel(xl);a.set_ylabel(yl);a.set_title(f"rho={r:+.2f}, p={p:.2g}",fontsize=10)
ax[0].legend(frameon=False,fontsize=8);plt.suptitle("CPTAC glioma (n=75): metabolism does not reach p53; histone acetylation vs p53 is inverse",fontsize=10)
plt.tight_layout();plt.savefig("matrices/figures/fig3_proxies_vs_p53.png",dpi=160);plt.close()
# Fig 4: CCLE
T=pd.read_csv("matrices/ccle_p53_split_table.csv",index_col=0)
f,ax=plt.subplots(1,3,figsize=(13,4.1))
V=T.dropna(subset=["tp53_mut","p53_score"]);V=V.assign(m=V.tp53_mut.astype(bool))
box(ax[0],[V.p53_score[~V.m].sample(300,random_state=0),V.p53_score[V.m].sample(300,random_state=0)],["TP53 wt","TP53 mut"],[BL,RD],"p53-output score","CCLE: score validates (p=6e-147)\n(300 random lines per group shown)")
for a,(y,yl) in zip(ax[1:],[("pantothenate","Pantothenate"),("pg3","3-phosphoglycerate")]):
    d=T[[y,"acidx"]].dropna();r,p=stats.spearmanr(d[y],d.acidx);a.scatter(d[y],d.acidx,s=9,c=BL,alpha=.5)
    b=np.polyfit(d[y],d.acidx,1);xs=np.linspace(d[y].min(),d[y].max(),50);a.plot(xs,np.polyval(b,xs),c=RD,lw=1.5);a.set_xlabel(yl);a.set_ylabel("Histone acetylation index");a.set_title(f"CCLE (n={len(d)}): rho={r:+.2f}, p={p:.1g}",fontsize=10)
plt.tight_layout();plt.savefig("matrices/figures/fig4_ccle.png",dpi=160);plt.close()
# Fig 5: IDH acetylome volcano + histone shift
R=pd.read_csv("matrices/idh_mut_vs_wt_acetyl_sites.csv");R["is_hist"]=R.site.str.match(r"acetyl:(H1|H2A|H2B|H3|H4|HIST|H2AZ|H2AX)")
f,ax=plt.subplots(1,2,figsize=(11,4.3))
ax[0].scatter(R.median_diff[~R.is_hist],-np.log10(R.p[~R.is_hist]),s=6,c=GR,alpha=.5,label="other sites");ax[0].scatter(R.median_diff[R.is_hist],-np.log10(R.p[R.is_hist]),s=12,c=RD,label="histone sites")
ax[0].axhline(-np.log10(0.05/len(R)),ls="--",c="k",lw=.8);ax[0].set_xlabel("Median difference (IDH mut - wt)");ax[0].set_ylabel("-log10 p");ax[0].set_title("Site-by-site: nothing passes FDR (n=6 mutants)",fontsize=10);ax[0].legend(frameon=False,fontsize=8)
ax[1].hist(R.median_diff[~R.is_hist],bins=40,alpha=.6,color=GR,density=True,label="other sites");ax[1].hist(R.median_diff[R.is_hist],bins=25,alpha=.7,color=RD,density=True,label="histone sites")
ax[1].set_xlabel("Median difference (IDH mut - wt)");ax[1].set_title("Histone sites shift up in IDH-mutant (77% higher)",fontsize=10);ax[1].legend(frameon=False,fontsize=8)
plt.tight_layout();plt.savefig("matrices/figures/fig5_IDH_acetylome.png",dpi=160);plt.close()
# Fig 6: writers/erasers
C=pd.read_csv("matrices/acetylcoa_machinery_correlations.csv")
S=C[(C.layer=="protein")&(C.outcome=="hist_idx")&C.group.str.startswith(("writers","erasers"))].sort_values("rho_adj_composition")
f,ax=plt.subplots(figsize=(6,4));ax.barh(S.gene,S.rho_adj_composition,color=[BL if g.startswith("writers") else RD for g in S.group]);ax.axvline(0,c="k",lw=.8)
ax.set_xlabel("Partial rho with histone acetylation index (protein, adj. composition)");ax.set_title("Histone acetylation tracks writers AND erasers\n(blue = writers, red = erasers)",fontsize=10)
plt.tight_layout();plt.savefig("matrices/figures/fig6_writers_erasers.png",dpi=160);plt.close()
print("done")
