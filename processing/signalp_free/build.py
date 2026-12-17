import sys, gzip, re, random
sys.path.insert(0,'/home/user/proc')
import processing as P
import numpy as np

sig = P.load_uniprot_signal('/home/user/turnover/ref/up_sig.tsv.gz')
prot = P.load_proteome('/home/user/turnover/ref/up_human.fasta.gz')
rows=[]
for g,(has,end,tm) in sig.items():
    s=prot.get(g)
    if not s or len(s)<30: continue
    if not set(s[:70]) <= set("ACDEFGHIKLMNPQRSTVWY"): continue
    if has and not end: continue
    rows.append((g, s, 1 if has else 0, end or 0, 1 if tm else 0))
print(f"{len(rows)} proteins; {sum(r[2] for r in rows)} with signal peptide; "
      f"{sum(r[4] for r in rows)} with TM; "
      f"{sum(1 for r in rows if r[4] and not r[2])} TM-without-SP negatives", file=sys.stderr)
np.save("rows.npy", np.array(rows, dtype=object), allow_pickle=True)
ends=[r[3] for r in rows if r[2]]
print("signal peptide length: median %d, 10-90%% %d-%d" % (np.median(ends), np.percentile(ends,10), np.percentile(ends,90)), file=sys.stderr)
