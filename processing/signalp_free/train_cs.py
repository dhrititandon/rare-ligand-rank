import numpy as np, sys
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import GroupKFold
AAS="ACDEFGHIKLMNPQRSTVWY"; IDX={a:i for i,a in enumerate(AAS)}
# von Heijne window: positions -13..+2 relative to the cleavage site
LO,HI=-13,2
def win(s,cs):
    # cs = last residue of the signal peptide (1-based); cleavage after it
    out=[]
    for off in range(LO,HI+1):
        p=cs-1+off if off<0 else cs-1+off
        out.append(s[p] if 0<=p<len(s) else None)
    return out
def enc(w):
    x=np.zeros((HI-LO+1)*20)
    for i,a in enumerate(w):
        if a in IDX: x[i*20+IDX[a]]=1
    return x
rows=np.load("rows.npy",allow_pickle=True)
pos=[r for r in rows if int(r[2])==1 and 15<=int(r[3])<=40]
print(f"{len(pos)} signal peptides with a cleavage site in 15..40", file=sys.stderr)
X=[];y=[];g=[]
for k,r in enumerate(pos):
    s=r[1]; true=int(r[3])
    for cand in range(15,41):
        if cand+2>len(s): continue
        X.append(enc(win(s,cand))); y.append(1 if cand==true else 0); g.append(k)
X=np.array(X); y=np.array(y); g=np.array(g)
print(f"{len(y)} candidate sites, {y.sum()} true", file=sys.stderr)
oof=np.zeros(len(y))
for tr,te in GroupKFold(5).split(X,y,groups=g):
    m=LogisticRegression(C=0.05,max_iter=2000).fit(X[tr],y[tr])
    oof[te]=m.predict_proba(X[te])[:,1]
# per-protein argmax accuracy
import collections
best=collections.defaultdict(lambda:(-1,None))
truth={}
for i in range(len(y)):
    if oof[i]>best[g[i]][0]: best[g[i]]=(oof[i],i)
    if y[i]==1: truth[g[i]]=i
hit=sum(1 for k in truth if best[k][1]==truth[k])
# within +-1 and +-2
def cand_of(i): return 15+ (i - np.where(g==g[i])[0][0])
near1=near2=0
for k in truth:
    bi=best[k][1]; ti=truth[k]
    d=abs(cand_of(bi)-cand_of(ti))
    near1+= d<=1; near2+= d<=2
n=len(truth)
print(f"cleavage site, cross-validated, {n} proteins:")
print(f"  exact        {hit/n:.3f}")
print(f"  within +-1   {near1/n:.3f}")
print(f"  within +-2   {near2/n:.3f}")
m=LogisticRegression(C=0.05,max_iter=2000).fit(X,y)
np.savez("cs_model.npz",coef=m.coef_,intercept=m.intercept_)
print("saved cs_model.npz")
