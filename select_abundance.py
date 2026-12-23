#!/usr/bin/env python3
"""Pick the transcripts worth making peptides from, before any peptide exists.

Plain TPM asks "is this abundant?". Most antigen pipelines ask a different
question: "is this abundant HERE and not in the control?". This script asks
the second one, and hands the rest of the pipeline a single-column abundance
table containing only the transcripts that passed, still carrying their real
TPM so the downstream abundance weighting keeps ranking the more expressed
ones higher.

    python select_abundance.py \
        --matrix tpm_matrix.tsv \
        --group WT=sampleA,sampleC \
        --group Mut=sampleD,sampleE \
        --test Mut --reference WT \
        --mode differential \
        --out mut_selected.tsv --report selection_report.txt

--matrix is your own table: one row per gene or transcript, one column per
sample, with the sample column headers exactly as you name them in --group.
Columns you do not put in a group are ignored, so a matrix with extra samples
needs no editing.

THE TWO MODES

  differential   kept if the test group is higher than the reference by at
                 least --min-log2fc, and reaches --min-tpm in the test group.
                 This is the usual question.

  unique         kept if the transcript is ON in the test group and OFF in the
                 reference: at least --min-tpm in at least --min-samples test
                 samples, and at or below --max-off-tpm in EVERY reference
                 sample. A gene at 40 TPM in mutant and 0.2 in wild type is
                 unique; one at 40 against 12 is differential but not unique.

  either         the union. Use it when you want both populations ranked
                 together; the selection column says which rule each row met.

WHAT THIS IS NOT

With two or three samples a group there is no usable statistics, and this does
not pretend otherwise. The filter is on effect size and on presence/absence,
which is what a fold-change cutoff really is. A Welch t-test is reported when
a group has at least three samples, as a sanity column only: it is not used to
select, it is not corrected for multiple testing, and with n=3 it is badly
underpowered. If you want calibrated differential expression, run DESeq2 or
limma-voom on the counts and feed this script the result, or feed the pipeline
your own shortlist directly.

A ratio of TPMs is also not a ratio of molecules if library composition
shifted, which it does when a treatment switches a large fraction of the
transcriptome. Nothing here can see that.
"""
from __future__ import annotations
import argparse
import csv
import gzip
import math
import os
import sys


def opener(path):
    return (gzip.open(path, "rt") if path.endswith(".gz")
            else open(path, newline=""))


def log(msg):
    print(msg, file=sys.stderr)


# Candidate id columns, most specific first. transcript_id leads because a
# transcript-level matrix is the finer-grained input and usually carries a
# gene column too: keying such a table on the gene column lands every
# transcript of a gene on one key and discards all but one row. A gene-level
# matrix has no transcript column, so it falls through to gene_symbol as
# before.
ID_KEYS = ("transcript_id", "transcript", "target_id", "gene_symbol", "gene",
           "gene_name", "symbol", "gene_id", "name", "id", "feature")


def choose_id_column(path, delim, cols, forced=None):
    """Pick the id column, and refuse to collapse rows onto a repeated id.

    ID_KEYS puts transcript_id first, so a transcript-level matrix is keyed on
    the transcript even when it also carries a gene column. Keying such a
    table on the gene column lands every transcript of a gene on one key and
    discards all but one row; quantified fusion junctions are the worst case,
    because many junctions of one gene pair share a symbol, so a whole
    junction set becomes a single row. A gene-level matrix has no transcript
    column and falls through to gene_symbol.

    The id column decides what every number downstream is about, so it is
    never guessed around beyond that order. Candidates are counted for
    repeats and, if the chosen one repeats, the run stops and names the
    alternatives rather than silently overwriting rows. `--id-column` then
    says which to use, including the repeating one if collapsing really is
    what you want.
    """
    low = {c.strip().lower(): c for c in cols}
    candidates = [low[k] for k in ID_KEYS if k in low] or [cols[0]]
    if forced is not None:
        match = low.get(forced.strip().lower())
        if match is None:
            sys.exit(f"--id-column {forced!r} is not a column of {path}. "
                     f"Columns: {', '.join(cols)}")
        return match

    dup = {c: 0 for c in candidates}
    seen = {c: set() for c in candidates}
    with opener(path) as fh:
        for r in csv.DictReader(fh, delimiter=delim):
            for c in candidates:
                key = (r.get(c) or "").strip()
                if not key:
                    continue
                if key in seen[c]:
                    dup[c] += 1
                else:
                    seen[c].add(key)
    chosen = candidates[0]
    if dup[chosen] == 0:
        return chosen

    unique = [c for c in candidates if dup[c] == 0]
    detail = ", ".join(f"'{c}' ({dup[c]:,} repeats)" if dup[c]
                       else f"'{c}' (unique)" for c in candidates)
    hint = (f"Pass --id-column {unique[0]!r} to key on that instead"
            if unique else
            "No candidate column is unique, so this matrix has no usable "
            "identifier as it stands")
    sys.exit(
        f"{path}: the id column '{chosen}' has {dup[chosen]:,} repeated "
        f"values, so {dup[chosen]:,} rows would be collapsed onto other rows "
        f"and silently discarded. Refusing to guess.\n"
        f"  candidate id columns: {detail}\n"
        f"  {hint}, or pass --id-column {chosen!r} to accept the collapse "
        f"deliberately (the last row of each repeated id wins).")


def read_matrix(path, id_column=None):
    """-> (id_column_name, [sample names], {id: {sample: value}})."""
    with opener(path) as fh:
        head = fh.readline()
    delim = "\t" if "\t" in head else ("," if "," in head else None)
    if delim is None:
        sys.exit(f"{path}: could not tell the delimiter from the header line")
    with opener(path) as fh:
        cols = [c for c in (csv.DictReader(fh, delimiter=delim).fieldnames
                            or []) if c is not None]
    if not cols:
        sys.exit(f"{path}: no header line")
    gcol = choose_id_column(path, delim, cols, id_column)
    with opener(path) as fh:
        rdr = csv.DictReader(fh, delimiter=delim)
        samples = [c for c in cols if c != gcol]
        rows = {}
        for r in rdr:
            key = (r.get(gcol) or "").strip()
            if not key:
                continue
            vals = {}
            for s in samples:
                v = (r.get(s) or "").strip()
                try:
                    vals[s] = float(v)
                except (TypeError, ValueError):
                    vals[s] = None
            # Only reachable when --id-column deliberately names a
            # repeating column, which choose_id_column spells out. Last row
            # wins there, but say so for every collapse rather than hide it.
            if key in rows:
                log(f"  WARNING: '{key}' appears more than once in --matrix "
                    f"under id column '{gcol}'; keeping the last row")
            rows[key] = vals
    return gcol, samples, rows


def parse_groups(specs, samples):
    """['WT=a,c', 'Mut=d,e'] -> {'WT': ['a','c'], 'Mut': ['d','e']}."""
    groups, seen = {}, {}
    known = {s.strip().lower(): s for s in samples}
    for spec in specs:
        if "=" not in spec:
            sys.exit(f"--group {spec!r}: expected NAME=sample1,sample2")
        name, rest = spec.split("=", 1)
        name = name.strip()
        if not name:
            sys.exit(f"--group {spec!r}: the group needs a name")
        members = []
        for raw in rest.split(","):
            s = raw.strip()
            if not s:
                continue
            if s in samples:
                col = s
            elif s.lower() in known:
                col = known[s.lower()]
                log(f"  '{s}' matched column '{col}' ignoring case")
            else:
                sys.exit(
                    f"--group {name}: no column named {s!r} in the matrix.\n"
                    f"columns present: {', '.join(samples)}")
            if col in seen:
                sys.exit(f"sample '{col}' is in both {seen[col]} and {name}; "
                         f"a sample belongs to one group")
            seen[col] = name
            members.append(col)
        if not members:
            sys.exit(f"--group {name}: no samples listed")
        groups[name] = members
    return groups


def mean(xs):
    xs = [x for x in xs if x is not None]
    return sum(xs) / len(xs) if xs else None


def welch_t(a, b):
    """Welch's t and its two-sided p, or (None, None) if undefined.

    Reported as a sanity column only; never used to select. The p comes from
    a normal approximation to the t distribution, which is optimistic at the
    small n this is used at. That is one more reason not to select on it.
    """
    a = [x for x in a if x is not None]
    b = [x for x in b if x is not None]
    if len(a) < 3 or len(b) < 3:
        return None, None
    ma, mb = sum(a) / len(a), sum(b) / len(b)
    va = sum((x - ma) ** 2 for x in a) / (len(a) - 1)
    vb = sum((x - mb) ** 2 for x in b) / (len(b) - 1)
    se = math.sqrt(va / len(a) + vb / len(b))
    if se == 0:
        return None, None
    t = (ma - mb) / se
    p = math.erfc(abs(t) / math.sqrt(2))
    return t, p


def main():
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--matrix", required=True,
                    help="abundance matrix: one row per gene or transcript, "
                         "one column per sample")
    ap.add_argument("--group", action="append", required=True, metavar="NAME=s1,s2",
                    help="a sample group, e.g. --group Mut=sampleD,sampleE. "
                         "Repeat for each group. Column names must match the "
                         "matrix header.")
    ap.add_argument("--test", help="the group to select IN. Default: the "
                                   "second --group given.")
    ap.add_argument("--reference", help="the group to select AGAINST. "
                                        "Default: the first --group given.")
    ap.add_argument("--mode", choices=("differential", "unique", "either"),
                    default="differential",
                    help="differential: higher in --test by --min-log2fc. "
                         "unique: on in --test, off in --reference. "
                         "either: the union of the two. Default differential.")
    ap.add_argument("--min-log2fc", type=float, default=1.0,
                    help="differential mode: minimum log2(test/reference). "
                         "Default 1.0, a doubling.")
    ap.add_argument("--min-tpm", type=float, default=1.0,
                    help="minimum abundance in the test group for a "
                         "transcript to be worth tiling at all. Default 1.0.")
    ap.add_argument("--min-samples", type=int, default=0,
                    help="unique mode: how many test samples must reach "
                         "--min-tpm. Default: all of them.")
    ap.add_argument("--max-off-tpm", type=float, default=0.5,
                    help="unique mode: a transcript counts as off in the "
                         "reference only if EVERY reference sample is at or "
                         "below this. Default 0.5.")
    ap.add_argument("--pseudocount", type=float, default=1.0,
                    help="added to both group means before the ratio, so a "
                         "zero denominator does not give an infinite fold "
                         "change. Default 1.0 TPM. A larger value is more "
                         "conservative about low-abundance transcripts.")
    ap.add_argument("--id-column",
                    help="which column identifies a row. By default the "
                         "first of transcript_id, transcript, target_id, "
                         "gene_symbol, gene, gene_name, symbol, gene_id, "
                         "name, id, feature that the matrix has, so a "
                         "transcript-level table is keyed on the transcript "
                         "and a gene-level one on the gene. If that "
                         "column has repeated values the run stops and names "
                         "the alternatives, because collapsing rows onto a "
                         "repeated id discards data: a transcript-level "
                         "matrix that also carries gene_symbol is the usual "
                         "case. Pass the repeating column here to accept the "
                         "collapse deliberately; the last row of each "
                         "repeated id then wins")
    ap.add_argument("--out", required=True,
                    help="single-column abundance table for --tpm: the "
                         "selected transcripts with their test-group mean")
    ap.add_argument("--highlight-on", action="append", default=[],
                    metavar="SAMPLE",
                    help="mark a selected transcript when it is ON (at or "
                         "above --min-tpm) in this sample. Repeat for "
                         "several; ALL of them must be on. Adds a "
                         "'highlight' column to --out, which the pipeline "
                         "carries through to every candidate row, so you can "
                         "sort the ranked tables by it. Selection itself is "
                         "unchanged: this marks a subset, it does not "
                         "restrict one.")
    ap.add_argument("--highlight-any", default="", metavar="S1,S2",
                    help="and at least one of these samples must be on too. "
                         "Use it for 'present in my line of interest and in "
                         "at least one other'.")
    ap.add_argument("--stats", help="every transcript with its group means, "
                                    "per-sample values, fold change and "
                                    "whether it was kept")
    ap.add_argument("--report", help="what was selected and why")
    a = ap.parse_args()

    gcol, samples, rows = read_matrix(a.matrix, a.id_column)
    log(f"{len(rows):,} rows, {len(samples)} sample columns in {a.matrix}")
    groups = parse_groups(a.group, samples)
    names = list(groups)
    if len(names) < 2:
        sys.exit("two groups are needed: one to select in, one to select "
                 "against. Give --group twice.")
    test = a.test or names[1]
    ref = a.reference or names[0]
    for which, g in (("--test", test), ("--reference", ref)):
        if g not in groups:
            sys.exit(f"{which} {g!r} is not one of the groups: "
                     f"{', '.join(names)}")
    if test == ref:
        sys.exit("--test and --reference are the same group")
    t_s, r_s = groups[test], groups[ref]
    need = a.min_samples if a.min_samples > 0 else len(t_s)
    if need > len(t_s):
        sys.exit(f"--min-samples {need} but {test} has {len(t_s)} samples")
    log(f"test {test} = {', '.join(t_s)}")
    log(f"reference {ref} = {', '.join(r_s)}")
    log(f"mode {a.mode}")
    if a.mode in ("differential", "either") and min(len(t_s), len(r_s)) < 3:
        log("  note: fewer than 3 samples in a group, so no test statistic is "
            "reported. Selection is on effect size, which is the honest thing "
            "to do at this n.")

    hl_on = [x.strip() for x in a.highlight_on if x.strip()]
    hl_any = [x.strip() for x in a.highlight_any.split(",") if x.strip()]
    for s_ in hl_on + hl_any:
        if s_ not in samples:
            sys.exit(f"--highlight sample {s_!r} is not a column of "
                     f"{a.matrix}. Columns: {', '.join(samples)}")
    if hl_on or hl_any:
        log(f"highlighting transcripts on in {', '.join(hl_on) or '(none)'}"
            + (f" and in at least one of {', '.join(hl_any)}" if hl_any
               else ""))

    out_rows, stats = [], []
    n_diff = n_uniq = n_both = n_hl = 0
    for key, vals in sorted(rows.items()):
        tv = [vals[s] for s in t_s]
        rv = [vals[s] for s in r_s]
        tm, rm = mean(tv), mean(rv)
        if tm is None or rm is None:
            stats.append({"id": key, "kept": "0", "reason": "missing values"})
            continue
        pc = a.pseudocount
        lfc = math.log2((tm + pc) / (rm + pc))
        on = sum(1 for v in tv if v is not None and v >= a.min_tpm)
        off = all(v is not None and v <= a.max_off_tpm for v in rv)
        is_diff = (lfc >= a.min_log2fc) and (tm >= a.min_tpm)
        is_uniq = (on >= need) and off
        keep = {"differential": is_diff, "unique": is_uniq,
                "either": is_diff or is_uniq}[a.mode]
        t_stat, p = welch_t(tv, rv)
        sel = ("differential+unique" if is_diff and is_uniq else
               "differential" if is_diff else "unique" if is_uniq else "")
        hl = ""
        if keep and (hl_on or hl_any):
            on_all = all(vals.get(s_) is not None and vals[s_] >= a.min_tpm
                         for s_ in hl_on)
            on_any = (not hl_any) or any(
                vals.get(s_) is not None and vals[s_] >= a.min_tpm
                for s_ in hl_any)
            if on_all and on_any:
                hl, n_hl = "1", n_hl + 1
        if keep:
            if is_diff and is_uniq:
                n_both += 1
            elif is_diff:
                n_diff += 1
            else:
                n_uniq += 1
            out_rows.append((key, tm, sel, lfc, hl))
        stats.append({
            "id": key, "kept": "1" if keep else "0",
            "selection": sel, "highlight": hl,
            **{f"tpm_{s_}": ("" if vals.get(s_) is None
                             else f"{vals[s_]:.4f}") for s_ in samples},
            f"mean_{test}": f"{tm:.4f}", f"mean_{ref}": f"{rm:.4f}",
            "log2fc": f"{lfc:.4f}",
            "test_samples_on": str(on),
            "reference_all_off": "1" if off else "0",
            "welch_t": "" if t_stat is None else f"{t_stat:.3f}",
            "welch_p_uncorrected": "" if p is None else f"{p:.4g}",
            "reason": "" if keep else "did not meet the rule"})

    if not out_rows:
        sys.exit(
            f"nothing passed in {a.mode} mode, so there is nothing to tile.\n"
            f"Loosen --min-log2fc ({a.min_log2fc}) or --min-tpm "
            f"({a.min_tpm}), or in unique mode --max-off-tpm "
            f"({a.max_off_tpm}).\n"
            f"Write --stats to see how close each transcript came.")

    with open(a.out, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        # The header carries the id column's real name, not a fixed
        # "gene_symbol": a transcript-keyed table labelled gene_symbol is a
        # lie about its own contents, and run_pipeline.py's --tpm reader
        # accepts transcript_id just as well.
        w.writerow([gcol, "tpm", "selection", "log2fc", "highlight"])
        for key, tm, sel, lfc, hl in out_rows:
            w.writerow([key, f"{tm:.4f}", sel, f"{lfc:.4f}", hl])
    log(f"wrote {a.out} ({len(out_rows):,} of {len(rows):,} transcripts, "
        f"abundance = the {test} mean)")

    if a.stats:
        keys, order = set(), []
        for r in stats:
            for k in r:
                if k not in keys:
                    keys.add(k); order.append(k)
        with open(a.stats, "w", newline="") as fh:
            w = csv.DictWriter(fh, delimiter="\t", fieldnames=order,
                               extrasaction="ignore", lineterminator="\n")
            w.writeheader()
            for r in stats:
                w.writerow(r)
        log(f"wrote {a.stats}")

    if a.report:
        with open(a.report, "w") as fh:
            fh.write(f"matrix: {a.matrix}\n")
            fh.write(f"test group:      {test} = {', '.join(t_s)}\n")
            fh.write(f"reference group: {ref} = {', '.join(r_s)}\n")
            for n, m in groups.items():
                if n not in (test, ref):
                    fh.write(f"unused group:    {n} = {', '.join(m)}\n")
            unused = [s for s in samples
                      if not any(s in m for m in groups.values())]
            if unused:
                fh.write(f"columns ignored: {', '.join(unused)}\n")
            fh.write(f"\nmode: {a.mode}\n")
            fh.write(f"  min log2 fold change: {a.min_log2fc}\n")
            fh.write(f"  min TPM in {test}: {a.min_tpm}\n")
            if a.mode in ("unique", "either"):
                fh.write(f"  samples of {test} that must be on: {need} of "
                         f"{len(t_s)}\n")
                fh.write(f"  every sample of {ref} at or below: "
                         f"{a.max_off_tpm}\n")
            fh.write(f"  pseudocount on both means: {a.pseudocount}\n")
            fh.write(f"\nselected {len(out_rows):,} of {len(rows):,}\n")
            fh.write(f"  differential only: {n_diff:,}\n")
            fh.write(f"  unique only:       {n_uniq:,}\n")
            fh.write(f"  both rules:        {n_both:,}\n")
            fh.write(f"\nabundance passed on: the {test} group mean, so the "
                     f"ranking still weights the more expressed of the "
                     f"selected transcripts higher.\n")
            fh.write("\ncaveats\n")
            if min(len(t_s), len(r_s)) < 3:
                fh.write(f"  - {min(len(t_s), len(r_s))} samples in the "
                         f"smaller group: no test statistic, selection is on "
                         f"effect size alone\n")
            fh.write("  - no statistical test selected anything here, and no "
                     "multiple-testing correction was applied. For calibrated "
                     "differential expression use DESeq2 or limma-voom on the "
                     "counts and feed the result in as the matrix\n")
            fh.write("  - a TPM ratio is not a molecule ratio if library "
                     "composition shifted between the groups\n")
        log(f"wrote {a.report}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
