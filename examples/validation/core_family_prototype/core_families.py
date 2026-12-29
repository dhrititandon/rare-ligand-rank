#!/usr/bin/env python3
"""Group a ranked candidate list into core families.

    python core_families.py scored.tsv --out annotated.tsv
    python core_families.py scored.tsv --out panel.tsv --one-per-family --top 50

A shortlist of N peptides is not a shortlist of N hypotheses. Tiling a protein,
or walking a fusion breakpoint, produces peptides that are length variants and
shifted windows of the same stretch of sequence: QFIDSSWYL, LQFIDSSWYL,
FIDSSWYL, TLQFIDSSWYL. They share a core, they tend to score alike, and
ordering all of them spends synthesis slots on one hypothesis.

Two grouping rules are available, and they answer different questions.

`--link leader` (default) walks the ranking from the top. Each peptide joins
the first family head it overlaps by at least `--min-overlap` residues, or
becomes a head itself. A family is therefore "the peptides that overlap this
head", which is a window — a core.

`--link components` takes the connected components of the same overlap
relation. Chains join up, so for input tiled at step 1 an entire protein
becomes one family: adjacent 9-mers share 8 residues, so every window links to
the next. That makes it a count of distinct **loci**, not of cores. Useful,
but it is not a core count and should not be reported as one.

This reads the tool's output and does not change the score. `core_family` and
`family_size` are annotations; `family_rank` is 1 for the member that already
ranked highest. `--one-per-family` keeps only those, so `--top N` returns N
distinct cores.

A caveat worth keeping in view: collapsing a family to its best-scoring member
assumes the ranking picks the right length variant, and validation arm 1 next
door is a case where it does not — there the top-ranked member of the
QFIDS/SWYL family is a peptide the paper tested and found negative, and the
true positive is second. Grouping makes a panel cover more distinct cores. It
does not make the choice within a core any better, and where a family matters
the honest move may be to order the whole family rather than its head.
"""
from __future__ import annotations

import argparse
import csv
import sys


def windows(p, k):
    return {p[i:i + k] for i in range(len(p) - k + 1)} if len(p) >= k else set()


def group_leader(order, min_overlap):
    """Greedy leader clustering down the ranking. No chaining.

    Returns {peptide: head}. A peptide joins the first head it shares a
    contiguous window of `min_overlap` residues with; otherwise it opens a
    family of its own.
    """
    heads: list[str] = []
    head_windows: list[set[str]] = []
    index: dict[str, list[int]] = {}       # window -> heads carrying it
    assign: dict[str, str] = {}
    for p in order:
        ws = windows(p, min_overlap)
        hit = None
        for w in ws:
            for h in index.get(w, ()):
                if hit is None or h < hit:
                    hit = h               # earliest head wins: it ranked higher
        if hit is None:
            heads.append(p)
            head_windows.append(ws)
            for w in ws:
                index.setdefault(w, []).append(len(heads) - 1)
            assign[p] = p
        else:
            assign[p] = heads[hit]
    return assign


def group_components(peptides, min_overlap):
    """Connected components of the same overlap relation. Chains join up."""
    parent: dict[str, str] = {p: p for p in peptides}

    def find(x):
        root = x
        while parent[root] != root:
            root = parent[root]
        while parent[x] != root:
            parent[x], x = root, parent[x]
        return root

    seen: dict[str, str] = {}
    for p in peptides:
        for w in windows(p, min_overlap):
            if w in seen:
                ra, rb = find(seen[w]), find(p)
                if ra != rb:
                    parent[rb] = ra
            else:
                seen[w] = p
    return {p: find(p) for p in peptides}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("scored", help="a rareligand.cli output TSV")
    ap.add_argument("--out", required=True)
    ap.add_argument("--link", choices=("leader", "components"),
                    default="leader",
                    help="leader (default): families are windows around a "
                         "head, no chaining. components: connected "
                         "components, which counts loci, not cores")
    ap.add_argument("--min-overlap", type=int, default=8,
                    help="shared contiguous residues that join a family "
                         "(default 8, the shortest class-I ligand)")
    ap.add_argument("--one-per-family", action="store_true",
                    help="keep only each family's highest-ranked member")
    ap.add_argument("--top", type=int,
                    help="keep only the first N rows, after any collapsing")
    a = ap.parse_args()

    with open(a.scored) as fh:
        rdr = csv.DictReader(fh, delimiter="\t")
        rows = list(rdr)
        cols = list(rdr.fieldnames or [])
    if "peptide" not in cols:
        sys.exit(f"{a.scored}: no peptide column")

    # The tool writes its output already ranked, best first. Unranked rows
    # (empty blind_spot_score, unknown abundance) sit at the end; they are
    # annotated but never made a family head.
    order = [r["peptide"] for r in rows]
    pos = {p: i for i, p in enumerate(order)}
    rankable = {r["peptide"] for r in rows
                if (r.get("blind_spot_score") or "").strip()}
    ranked_order = [p for p in order if p in rankable]

    if a.link == "leader":
        fam = group_leader(ranked_order, a.min_overlap)
        # Unranked rows are attached to a head if they overlap one, else alone.
        tail = [p for p in order if p not in rankable]
        if tail:
            fam.update({p: p for p in tail})
    else:
        fam = group_components(order, a.min_overlap)

    members: dict[str, list[str]] = {}
    for p, root in fam.items():
        members.setdefault(root, []).append(p)
    head = {root: min(ms, key=lambda p: pos[p]) for root, ms in members.items()}

    for r in rows:
        root = fam[r["peptide"]]
        ms = members[root]
        r["core_family"] = head[root]
        r["family_size"] = str(len(ms))
        same = sorted((m for m in ms if m in rankable), key=lambda p: pos[p])
        r["family_rank"] = (str(same.index(r["peptide"]) + 1)
                            if r["peptide"] in rankable else "")

    out_rows = rows
    if a.one_per_family:
        out_rows = [r for r in rows if r["family_rank"] in ("1", "")]
    if a.top:
        out_rows = out_rows[:a.top]

    with open(a.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, delimiter="\t",
                           fieldnames=cols + ["core_family", "family_size",
                                              "family_rank"])
        w.writeheader()
        w.writerows(out_rows)

    n_fam = len({fam[p] for p in ranked_order})
    big = sorted((len(ms) for ms in members.values()), reverse=True)[:5]
    per = len(ranked_order) / n_fam if n_fam else float("nan")
    print(f"{len(rows):,} peptides, {len(ranked_order):,} ranked -> "
          f"{n_fam:,} families by --link {a.link} at overlap "
          f"{a.min_overlap} ({per:.2f} per family)")
    print(f"largest families: {big}")
    print(f"wrote {a.out}: {len(out_rows):,} rows")


if __name__ == "__main__":
    main()
