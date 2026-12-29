#!/usr/bin/env python3
"""Turn the FUS| rows of a transcript TPM matrix into an Arriba-shaped
fusions.tsv.

Two modes:
  --coords-only   write the breakpoints and leave peptide_sequence empty,
                  i.e. exactly the information the matrix carries.
  (default)       additionally translate each fusion from GENCODE transcript
                  models + genome FASTA, which is the job a fusion caller
                  normally does, and fill peptide_sequence with the '|'
                  breakpoint marker and lower case after a frameshift.
"""
import argparse, gzip, sys, re
from collections import defaultdict

CODON = {}
_b = "TCAG"
_aa = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
i = 0
for a in _b:
    for b in _b:
        for c in _b:
            CODON[a+b+c] = _aa[i]; i += 1

def comp(s):
    return s.translate(str.maketrans("ACGTNacgtn", "TGCANtgcan"))

def translate(nt):
    return "".join(CODON.get(nt[j:j+3].upper(), "X") for j in range(0, len(nt)-2, 3))

def op(p):
    return gzip.open(p, "rt") if p.endswith(".gz") else open(p)

# ---------------------------------------------------------------- GTF
def load_gtf(path, wanted):
    """-> {gene_symbol: {tx_id: {'chrom','strand','exons':[(s,e)],'cds':[(s,e)]}}}"""
    tx = defaultdict(lambda: {"chrom": None, "strand": None, "exons": [], "cds": [], "gene": None})
    keep = set()
    with op(path) as fh:
        for line in fh:
            if line[0] == "#":
                continue
            f = line.rstrip("\n").split("\t")
            if f[2] not in ("exon", "CDS"):
                continue
            at = f[8]
            g = re.search(r'gene_name "([^"]+)"', at)
            if not g or g.group(1) not in wanted:
                continue
            t = re.search(r'transcript_id "([^"]+)"', at)
            if not t:
                continue
            tid = t.group(1)
            d = tx[tid]
            d["chrom"], d["strand"], d["gene"] = f[0], f[6], g.group(1)
            d["exons" if f[2] == "exon" else "cds"].append((int(f[3]), int(f[4])))
            keep.add(tid)
    by_gene = defaultdict(dict)
    # sorted(), not set order: dict insertion order below decides which
    # transcript pick_tx sees first, and a set's order follows the process's
    # string hash seed. Without this the script returns a different fused
    # protein between runs wherever two transcripts tie on CDS length.
    for tid in sorted(keep):
        d = tx[tid]
        d["exons"].sort(); d["cds"].sort()
        by_gene[d["gene"]][tid] = d
    return by_gene

# ---------------------------------------------------------------- genome
def load_genome(path, chroms):
    seq, cur, buf = {}, None, []
    with op(path) as fh:
        for line in fh:
            if line[0] == ">":
                if cur in chroms:
                    seq[cur] = "".join(buf)
                cur = line[1:].split()[0]
                buf = []
            elif cur in chroms:
                buf.append(line.strip())
    if cur in chroms:
        seq[cur] = "".join(buf)
    return seq

def spliced(seq, chrom, blocks, strand):
    s = "".join(seq[chrom][a-1:b] for a, b in blocks)
    return comp(s)[::-1] if strand == "-" else s

def pick_tx(cands, bp, side):
    """Coding transcript whose EXON span contains the breakpoint; longest CDS wins.

    The containment test is on the exon span, not the CDS span, so a
    breakpoint in a UTR or an intron of the transcript passes. Ties on CDS
    length are broken on the transcript id, so the choice does not depend on
    iteration order.
    """
    best = None
    for tid in sorted(cands):
        d = cands[tid]
        if not d["cds"]:
            continue
        lo, hi = d["exons"][0][0], d["exons"][-1][1]
        if not (lo <= bp <= hi):
            continue
        n = sum(b - a + 1 for a, b in d["cds"])
        if best is None or n > best[2] or (n == best[2] and tid < best[0]):
            best = (tid, d, n)
    return best

def cut5(d, seq, bp):
    """CDS start -> breakpoint, on the transcript."""
    st = d["strand"]
    cds = d["cds"]
    cstart = cds[0][0] if st == "+" else cds[-1][1]
    blocks = []
    for a, b in d["exons"]:
        lo = max(a, min(cstart, bp)) if st == "+" else a
        hi = min(b, max(cstart, bp)) if st == "+" else b
        if st == "+":
            lo, hi = max(a, cstart), min(b, bp)
        else:
            lo, hi = max(a, bp), min(b, cstart)
        if lo <= hi:
            blocks.append((lo, hi))
    if not blocks:
        return None
    return spliced(seq, d["chrom"], blocks, st)

def tx_offset(d, pos):
    """exonic nucleotides from the transcript's 5' end to pos."""
    st, n = d["strand"], 0
    for a, b in (d["exons"] if st == "+" else reversed(d["exons"])):
        if a <= pos <= b:
            return n + ((pos - a) if st == "+" else (b - pos))
        n += b - a + 1
    return None

def cut3(d, seq, bp):
    """breakpoint -> transcript end, and the signed distance from the
    3' partner's CDS start to the breakpoint, in transcript coordinates.
    Positive when the breakpoint lies upstream of the CDS start."""
    st = d["strand"]
    blocks = []
    for a, b in d["exons"]:
        lo, hi = (max(a, bp), b) if st == "+" else (a, min(b, bp))
        if lo <= hi:
            blocks.append((lo, hi))
    if not blocks:
        return None, None
    nt = spliced(seq, d["chrom"], blocks, st)
    cstart = d["cds"][0][0] if st == "+" else d["cds"][-1][1]
    o_c, o_b = tx_offset(d, cstart), tx_offset(d, bp)
    if o_c is None or o_b is None:
        return nt, None
    return nt, o_c - o_b


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--matrix", required=True)
    ap.add_argument("--gtf")
    ap.add_argument("--genome")
    ap.add_argument("--out", required=True)
    ap.add_argument("--coords-only", action="store_true")
    ap.add_argument("--report", default="")
    a = ap.parse_args()

    rows = []
    with op(a.matrix) as fh:
        head = fh.readline().rstrip("\n").split("\t")
        ti = head.index("transcript_id")
        tt = head.index("transcript_type")
        hc = head.index("high_confidence")
        fs = head.index("fusion_supported")
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if f[tt] != "fusion":
                continue
            p = f[ti].split("|")
            if len(p) != 4:
                continue
            g1, g2 = p[1].split("--", 1)
            rows.append({"id": f[ti], "g1": g1, "g2": g2, "b1": p[2], "b2": p[3],
                         "conf": "high" if f[hc] == "yes" else ("medium" if f[fs] == "yes" else "low")})
    sys.stderr.write(f"{len(rows):,} fusion junctions in the matrix\n")

    cols = ["gene1", "gene2", "breakpoint1", "breakpoint2", "confidence",
            "reading_frame", "peptide_sequence", "fusion_transcript"]
    stats = defaultdict(int)

    if not a.coords_only:
        genes = {r["g1"] for r in rows} | {r["g2"] for r in rows}
        sys.stderr.write(f"loading transcript models for {len(genes):,} gene symbols\n")
        gtf = load_gtf(a.gtf, genes)
        sys.stderr.write(f"  {len(gtf):,} of them found in the GTF\n")
        chroms = {r["b1"].split(":")[0] for r in rows} | {r["b2"].split(":")[0] for r in rows}
        sys.stderr.write(f"loading {len(chroms)} chromosomes\n")
        seq = load_genome(a.genome, chroms)

        for r in rows:
            c1, p1 = r["b1"].split(":"); c2, p2 = r["b2"].split(":")
            p1, p2 = int(p1), int(p2)
            t1 = pick_tx(gtf.get(r["g1"], {}), p1, 5)
            t2 = pick_tx(gtf.get(r["g2"], {}), p2, 3)
            if t1 is None or t2 is None:
                stats["no coding transcript model spanning the breakpoint"] += 1
                r["pep"] = ""; r["frame"] = "unknown"; continue
            d1, d2 = t1[1], t2[1]
            if d1["chrom"] != c1 or d2["chrom"] != c2:
                stats["gene symbol maps to a different chromosome"] += 1
                r["pep"] = ""; r["frame"] = "unknown"; continue
            n5 = cut5(d1, seq, p1)
            n3, k = cut3(d2, seq, p2)
            if not n5 or not n3:
                stats["breakpoint leaves no sequence on one side"] += 1
                r["pep"] = ""; r["frame"] = "unknown"; continue
            inframe = (k is not None) and ((len(n5) + k) % 3 == 0)
            prot = translate(n5 + n3)
            bp = len(n5) // 3
            stop = prot.find("*")
            if stop != -1:
                prot = prot[:stop]
            if bp >= len(prot):
                stats["stop codon before the breakpoint"] += 1
                r["pep"] = ""; r["frame"] = "stop-codon"; continue
            tail = prot[bp:]
            r["pep"] = prot[:bp] + "|" + (tail if inframe else tail.lower())
            r["frame"] = "in-frame" if inframe else "out-of-frame"
            stats["translated: " + r["frame"]] += 1
    else:
        for r in rows:
            r["pep"] = ""; r["frame"] = "unknown"

    with open(a.out, "w") as out:
        out.write("\t".join(cols) + "\n")
        for r in rows:
            out.write("\t".join([r["g1"], r["g2"], r["b1"], r["b2"], r["conf"],
                                 r["frame"], r["pep"], ""]) + "\n")
    for k, v in sorted(stats.items()):
        sys.stderr.write(f"  {v:,} {k}\n")
    if a.report:
        with open(a.report, "w") as fh:
            for k, v in sorted(stats.items()):
                fh.write(f"{v}\t{k}\n")

main()
