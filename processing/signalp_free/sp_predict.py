#!/usr/bin/env python3
"""Licence-free signal-peptide prediction for ORFs that are not in UniProt.

SignalP and Phobius both need an academic licence and a manual download.
DeepSig is GPLv3 but pins Python 3.8 and TensorFlow 2.2, which no longer
installs. This is a model fitted here, on UniProt's own human signal-peptide
annotations, so it needs no licence and no download.

    python sp_predict.py --fasta orfs.fasta --out sp_predictions.txt [--threshold 0.9]

Output is written in SignalP 6.0's `prediction_results.txt` format, so it
feeds `annotate_processing.py --signalp` unchanged.

HOW GOOD IT IS (5-fold cross-validated on 20,058 reviewed human proteins,
3,565 of them with an annotated signal peptide):

    presence, AUC overall                       0.973
    presence, AUC against TM-only negatives     0.937
    presence, AUC on proteins under 150 aa      0.985
    cleavage site, exact                        0.753
    cleavage site, within +/-2                  0.863

    threshold 0.5 : precision 0.85, recall 0.83
    threshold 0.7 : precision 0.90, recall 0.73
    threshold 0.9 : precision 0.93, recall 0.54   <- the default

The default threshold is 0.9 on purpose. In the ranker a signal-peptide call
lifts the C-terminal cleavage constraint, which removes a penalty and pushes
the row UP the ranking, so a false positive is more costly than a miss.

WHAT IT GETS WRONG: about 70% of its false positives are transmembrane
proteins, whose N-terminal hydrophobic helix looks like a signal peptide's
h-region. That is the same confusion SignalP has and Phobius was built to fix;
this model does not fix it. Treat a positive call on a protein with an
N-terminal TM helix as unresolved.

THE NUMBER THAT DOES NOT TRANSFER: the 0.985 on short proteins is measured on
short proteins that are in reviewed UniProt, which are mostly curated secreted
peptides and hormones — an easy, enriched set. lincRNA ORF microproteins are
not curated, not enriched for secretion, and not represented here at all. Do
not read 0.985 as the accuracy you will get on them.
"""
import argparse, os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))

AAS="ACDEFGHIKLMNPQRSTVWY"; IDX={a:i for i,a in enumerate(AAS)}
KD=dict(zip("ARNDCQEGHILKMFPSTWYV",
  [1.8,-4.5,-3.5,-3.5,2.5,-3.5,-3.5,-0.4,-3.2,4.5,3.8,-3.9,1.9,2.8,-1.6,-0.8,-0.7,-0.9,-1.3,4.2]))
CH={"D":-1,"E":-1,"K":1,"R":1}
N=35; LO,HI=-13,2


def presence_feats(s):
    x=np.zeros(N*20+8)
    for i,a in enumerate(s[:N]):
        if a in IDX: x[i*20+IDX[a]]=1
    h=np.array([KD.get(a,0) for a in s[:N]])
    x[N*20+0]=h[:5].mean(); x[N*20+1]=h[5:20].mean(); x[N*20+2]=h[20:35].mean()
    best=run=0
    for a in s[5:28]:
        run = run+1 if KD.get(a,0)>1.0 else 0
        best=max(best,run)
    x[N*20+3]=best
    x[N*20+4]=sum(CH.get(a,0) for a in s[:6])
    x[N*20+5]=max(float(np.convolve(h,np.ones(9)/9,mode="valid").max()),0.0) if len(h)>=9 else 0.0
    x[N*20+6]=s[:N].count("P")
    x[N*20+7]=len(s)
    return x


def cs_feats(s,cs):
    x=np.zeros((HI-LO+1)*20)
    for i,off in enumerate(range(LO,HI+1)):
        p=cs-1+off
        if 0<=p<len(s) and s[p] in IDX: x[i*20+IDX[s[p]]]=1
    return x


def read_fasta(p):
    name=None; buf=[]
    with open(p) as fh:
        for line in fh:
            line=line.strip()
            if line.startswith(">"):
                if name: yield name,"".join(buf)
                name=line[1:].split()[0]; buf=[]
            else: buf.append(line.upper())
    if name: yield name,"".join(buf)


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--fasta",required=True)
    ap.add_argument("--out",required=True)
    ap.add_argument("--threshold",type=float,default=0.9)
    ap.add_argument("--models", default=HERE,
                    help="directory holding sp_model.npz and cs_model.npz; "
                         "defaults to this script's own directory, so the "
                         "tool runs from anywhere")
    a=ap.parse_args()
    P=np.load(f"{a.models}/sp_model.npz"); C=np.load(f"{a.models}/cs_model.npz")
    coef,inter,mu,sd=P["coef"][0],P["intercept"][0],P["mu"],P["sd"]
    ccoef,cinter=C["coef"][0],C["intercept"][0]
    n=npos=nshort=0
    with open(a.out,"w") as out:
        out.write("# sp_predict.py (licence-free, fitted on UniProt human "
                  f"signal peptides); threshold {a.threshold}\n")
        out.write("# ID\tPrediction\tOTHER\tSP(Sec/SPI)\tCS Position\n")
        for name,s in read_fasta(a.fasta):
            n+=1
            if len(s)<20 or not set(s[:N]) <= set(AAS):
                nshort+=1
                out.write(f"{name}\tOTHER\t\t\tsequence too short or non-standard residues\n")
                continue
            z=float(((presence_feats(s)-mu)/sd) @ coef + inter)
            p=1/(1+np.exp(-z))
            if p < a.threshold:
                out.write(f"{name}\tOTHER\t{1-p:.4f}\t{p:.4f}\t\n")
                continue
            npos+=1
            best=(-1e9,None)
            for cand in range(15,41):
                if cand+2>len(s): break
                sc=float(cs_feats(s,cand) @ ccoef + cinter)
                if sc>best[0]: best=(sc,cand)
            cs=best[1] or 22
            out.write(f"{name}\tSP(Sec/SPI)\t{1-p:.4f}\t{p:.4f}\t"
                      f"CS pos: {cs}-{cs+1}. Probable protein\n")
    print(f"{n} sequences, {npos} called SP at threshold {a.threshold}, "
          f"{nshort} unscorable", file=sys.stderr)


if __name__=="__main__":
    main()
