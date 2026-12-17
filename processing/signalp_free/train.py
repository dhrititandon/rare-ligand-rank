import numpy as np, sys
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedKFold
from sklearn.metrics import roc_auc_score, average_precision_score
AAS="ACDEFGHIKLMNPQRSTVWY"
IDX={a:i for i,a in enumerate(AAS)}
KD=dict(zip("ARNDCQEGHILKMFPSTWYV",[1.8,-4.5,-3.5,-3.5,2.5,-3.5,-3.5,-0.4,-3.2,4.5,3.8,-3.9,1.9,2.8,-1.6,-0.8,-0.7,-0.9,-1.3,4.2]))
CH={"D":-1,"E":-1,"K":1,"R":1}
N=35
def feats(s):
    x=np.zeros(N*20+8)
    for i,a in enumerate(s[:N]):
        x[i*20+IDX[a]]=1
    h=np.array([KD.get(a,0) for a in s[:N]])
    x[N*20+0]=h[:5].mean(); x[N*20+1]=h[5:20].mean(); x[N*20+2]=h[20:35].mean()
    # longest run of hydrophobic residues in 5..25 (the h-region)
    best=run=0
    for a in s[5:28]:
        run = run+1 if KD.get(a,0)>1.0 else 0
        best=max(best,run)
    x[N*20+3]=best
    x[N*20+4]=sum(CH.get(a,0) for a in s[:6])
    x[N*20+5]=max((np.convolve(h,np.ones(9)/9,mode="valid")).max(),0) if len(h)>=9 else 0
    x[N*20+6]=s[:N].count("P")
    x[N*20+7]=len(s)
    return x
rows=np.load("rows.npy",allow_pickle=True)
X=np.array([feats(r[1]) for r in rows]); y=np.array([int(r[2]) for r in rows])
tm=np.array([int(r[4]) for r in rows]); L=np.array([len(r[1]) for r in rows])
mu,sd=X.mean(0),X.std(0); sd[sd==0]=1
Xs=(X-mu)/sd
oof=np.zeros(len(y))
for tr,te in StratifiedKFold(5,shuffle=True,random_state=0).split(Xs,y):
    m=LogisticRegression(C=0.1,max_iter=3000).fit(Xs[tr],y[tr])
    oof[te]=m.predict_proba(Xs[te])[:,1]
print(f"n={len(y)}  positives={y.sum()}")
print(f"AUC overall                     {roc_auc_score(y,oof):.4f}   AP {average_precision_score(y,oof):.4f}")
hard = (y==1)|((y==0)&(tm==1))
print(f"AUC vs TM-only negatives (hard) {roc_auc_score(y[hard],oof[hard]):.4f}")
short = L<150
print(f"AUC on proteins <150 aa         {roc_auc_score(y[short],oof[short]):.4f}  (n={short.sum()}, pos={y[short].sum()})")
for thr in [0.5,0.7,0.9]:
    p=oof>=thr
    tp=(p&(y==1)).sum(); fp=(p&(y==0)).sum(); fn=((~p)&(y==1)).sum()
    tmfp=(p&(y==0)&(tm==1)).sum()
    print(f"  thr {thr}: precision {tp/max(tp+fp,1):.3f} recall {tp/max(tp+fn,1):.3f}  "
          f"false positives {fp} of which {tmfp} are TM proteins")
np.save("oof.npy",oof)
m=LogisticRegression(C=0.1,max_iter=3000).fit(Xs,y)
np.savez("sp_model.npz",coef=m.coef_,intercept=m.intercept_,mu=mu,sd=sd)
print("saved sp_model.npz")
