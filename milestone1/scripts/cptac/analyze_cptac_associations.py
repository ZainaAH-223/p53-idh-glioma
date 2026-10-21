"""Pairwise acetyl-site x metabolite Spearman screen with BH FDR (CPTAC GBM, 75 matched cases). Run from milestone1/."""
import csv,gzip,math,statistics,time
from pathlib import Path
from collections import defaultdict
src='matrices/cptac_matched_sample_feature_matrix.csv.gz'
out=Path('matrices')
with gzip.open(src,'rt',newline='') as f:
    rr=csv.reader(f); headers=next(rr); rows=list(rr)
cases=[r[0] for r in rows]
assay_cols={'acetylome':[],'metabolome':[]}
for j,h in enumerate(headers[1:],1):
    assay_cols['acetylome' if h.startswith('acetyl:') else 'metabolome'].append((h,j))
def load_features(cols):
    result=[]
    for name,j in cols:
        vals=[]; mask=0
        for i,row in enumerate(rows):
            try: x=float(row[j]); x=x if math.isfinite(x) else None
            except (ValueError,IndexError): x=None
            vals.append(x)
            if x is not None: mask|=1<<i
        if mask.bit_count()>=60:
            result.append((name,vals,mask))
    return result
acetyl=load_features(assay_cols['acetylome']); metabolites=load_features(assay_cols['metabolome'])
# average ranks for ties, one-based.
def ranks(x):
    order=sorted(range(len(x)),key=x.__getitem__); out=[0.0]*len(x); k=0
    while k<len(order):
        e=k+1
        while e<len(order) and x[order[e]]==x[order[k]]: e+=1
        rank=(k+1+e)/2
        for t in range(k,e): out[order[t]]=rank
        k=e
    return out
def corr(x,y):
    n=len(x); mx=sum(x)/n; my=sum(y)/n
    xx=yy=xy=0.0
    for a,b in zip(x,y):
        da=a-mx; db=b-my; xx+=da*da; yy+=db*db; xy+=da*db
    if xx<=0 or yy<=0:return 0.0
    return max(-1.0,min(1.0,xy/math.sqrt(xx*yy)))
# Regularized incomplete beta, for two-sided t-test p values.
def betacf(a,b,x):
    qab=a+b; qap=a+1; qam=a-1; c=1.0; d=1-qab*x/qap
    if abs(d)<1e-300:d=1e-300
    d=1/d; h=d
    for m in range(1,201):
        m2=2*m; aa=m*(b-m)*x/((qam+m2)*(a+m2)); d=1+aa*d
        if abs(d)<1e-300:d=1e-300
        c=1+aa/c
        if abs(c)<1e-300:c=1e-300
        d=1/d; h*=d*c
        aa=-(a+m)*(qab+m)*x/((a+m2)*(qap+m2)); d=1+aa*d
        if abs(d)<1e-300:d=1e-300
        c=1+aa/c
        if abs(c)<1e-300:c=1e-300
        d=1/d; delta=d*c; h*=delta
        if abs(delta-1)<3e-14:break
    return h
def ibeta(a,b,x):
    if x<=0:return 0.0
    if x>=1:return 1.0
    bt=math.exp(math.lgamma(a+b)-math.lgamma(a)-math.lgamma(b)+a*math.log(x)+b*math.log1p(-x))
    if x<(a+1)/(a+b+2):return bt*betacf(a,b,x)/a
    return 1-bt*betacf(b,a,1-x)/b
def p_corr(r,n):
    if n<3:return 1.0
    if abs(r)>=1:return 0.0
    df=n-2; t2=r*r*df/max(1-r*r,1e-300); x=df/(df+t2)
    return max(0.0,min(1.0,ibeta(df/2,0.5,x)))
# Build vectors sorted by column once; iterate feature pairs by bitmask overlap.
meta=[]
pairs=[]; total=len(acetyl)*len(metabolites); t0=time.time()
for ai,(an,av,am) in enumerate(acetyl):
    for mn,mv,mm in metabolites:
        mask=am&mm; n=mask.bit_count()
        if n<50:continue
        idx=[i for i in range(len(cases)) if (mask>>i)&1]
        x=[av[i] for i in idx]; y=[mv[i] for i in idx]
        r=corr(ranks(x),ranks(y)); pval=p_corr(r,n)
        pairs.append([an,mn,n,r,pval])
    if (ai+1)%400==0:
        print(f'processed {ai+1}/{len(acetyl)} sites; retained pairs {len(pairs):,}',flush=True)
# BH over the entire prespecified screened family.
order=sorted(range(len(pairs)),key=lambda i:pairs[i][4]); m=len(order); qvals=[1.0]*m; running=1.0
for rankidx in range(m-1,-1,-1):
    i=order[rankidx]; running=min(running,pairs[i][4]*m/(rankidx+1)); qvals[i]=running
for i,pair in enumerate(pairs): pair.append(qvals[i])
# Save all screened pairs sorted by absolute rho, with nominal and adjusted p values.
pairs.sort(key=lambda z:(-abs(z[3]),z[4]))
allpath=out/'cptac_acetylome_metabolome_associations.csv.gz'
with gzip.open(allpath,'wt',newline='') as f:
    w=csv.writer(f); w.writerow(['acetylation_feature','metabolite_feature','n_cases','spearman_rho','p_value_approx','bh_fdr_q']); w.writerows(pairs)
# Extract sample distribution / feature prevalence summaries.
summary=out/'cptac_acetylome_metabolome_associations_summary.txt'
with open(summary,'w') as f:
    f.write('CPTAC GBM matched acetylome-metabolome association screen\n')
    f.write(f'Matched cases: {len(cases)}\n')
    f.write(f'Acetylation sites with >=60/75 measured values: {len(acetyl)} / {len(assay_cols["acetylome"])}\n')
    f.write(f'Metabolites with >=60/75 measured values: {len(metabolites)} / {len(assay_cols["metabolome"])}\n')
    f.write('Pairwise statistic: Spearman rank correlation, pairwise complete cases; require >=50 cases per pair.\n')
    f.write(f'Pairs tested: {len(pairs)} of {total}\n')
    f.write('P values use the conventional t approximation for correlation significance; BH FDR across all screened pairs.\n')
    f.write(f'Pairs with q<0.05: {sum(p[5]<0.05 for p in pairs)}\n')
    f.write('Top 30 by absolute Spearman rho:\n')
    for p in pairs[:30]:f.write(f'{p[0]}\t{p[1]}\tn={p[2]}\trho={p[3]:.4f}\tp={p[4]:.4g}\tq={p[5]:.4g}\n')
print('matched',len(cases),'eligible acetyl',len(acetyl),'metabolites',len(metabolites),'tested',len(pairs),'of',total,'q<.05',sum(p[5]<.05 for p in pairs),'seconds',round(time.time()-t0,1),flush=True)
print('summary',summary.resolve(),'all',allpath.resolve())
print('TOP10')
for p in pairs[:10]:print(p)
print('FDR<.05 TOP')
for p in [x for x in pairs if x[5]<.05][:10]:print(p)
