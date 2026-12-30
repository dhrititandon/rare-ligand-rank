#!/usr/bin/env python3
"""Sample a self-peptide background from the reference proteome.

    python make_background.py proteome/human.fasta.gz inputs/background.txt \
        --n 60000 --length 9 --seed 20231

The background answers one question only: where does a validated peptide sit
relative to ordinary self sequence of the same length, scored on the same
alleles? It is not a decoy set drawn from the same loci as the candidates, so
a high percentile against it says the peptide looks like a plausible ligand,
not that it beats the other candidates from its own transcript. For that
comparison use the junction window, which is the complete candidate space.
"""
import argparse
import gzip
import random


def read_fasta(path):
    op = gzip.open if path.endswith(".gz") else open
    seqs, cur = [], []
    with op(path, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                if cur:
                    seqs.append("".join(cur))
                    cur = []
            else:
                cur.append(line.strip())
    if cur:
        seqs.append("".join(cur))
    return seqs


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("proteome")
    ap.add_argument("out")
    ap.add_argument("--n", type=int, default=60000)
    ap.add_argument("--length", type=int, default=9)
    ap.add_argument("--seed", type=int, default=20231)
    a = ap.parse_args()

    AA = set("ACDEFGHIKLMNPQRSTVWY")
    seqs = [s for s in read_fasta(a.proteome) if len(s) >= a.length]
    rng = random.Random(a.seed)
    out = set()
    # Cap the attempts so a length no protein can supply cannot spin forever.
    for _ in range(a.n * 100):
        if len(out) >= a.n:
            break
        s = rng.choice(seqs)
        i = rng.randrange(0, len(s) - a.length + 1)
        p = s[i:i + a.length]
        if set(p) <= AA:
            out.add(p)
    if len(out) < a.n:
        raise SystemExit(
            f"only sampled {len(out):,} of {a.n:,} unique {a.length}-mers")
    with open(a.out, "w") as fh:
        fh.write("\n".join(sorted(out)) + "\n")
    print(f"wrote {a.out}: {len(out):,} unique {a.length}-mers "
          f"from {len(seqs):,} proteins, seed {a.seed}")


if __name__ == "__main__":
    main()
