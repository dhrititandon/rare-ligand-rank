"""Antigen-generation terms for the rare-ligand ranker.

Four terms, each in its own column, none silently folded into the score:

  proc_netcleave        C-terminal cleavage, NetCleave's MHC-I mass-spectrometry
                        model. Trained on eluted HLA ligands, so its specificity
                        is that of the proteasome mix that made those ligands,
                        which is immunoproteasome-weighted. Labelled
                        "immuno-shaped", not "immunoproteasome".
  proc_netchop_cterm    NetChop 3.1 C-term network (MHC-ligand trained).
  proc_netchop_20s      NetChop 3.1 20S network (in-vitro constitutive digest).
                        The 20S/C-term pair is the only constitutive-vs-induced
                        contrast available from a published model. Requires the
                        licensed NetChop binary; absent, these columns are empty
                        rather than imputed.
  erap1_trim            Rule-based N-terminal generation plausibility (below).
  signal_peptide        1 if the source protein carries a signal peptide.

Nothing here is a probability. Each column is a comparable ordering within one
run and across runs against the same reference.
"""
from __future__ import annotations
import os, re, subprocess, shutil, tempfile
import numpy as np

AAS = "ACDEFGHIKLMNPQRSTVWY"

# ---------------------------------------------------------------- cleavage

def netcleave_column(peptides, c_flanks, repo: str):
    """Immuno-shaped C-terminal cleavage score, or None where unscorable."""
    from netcleave_np import NetCleave, c_term_contexts
    nc = NetCleave(repo)
    ctx, ok = c_term_contexts(peptides, c_flanks)
    s = nc.predict(ctx)
    out = [None] * len(peptides)
    j = 0
    for i, good in enumerate(ok):
        if good:
            out[i] = float(s[j]); j += 1
    return out


def netchop_available() -> bool:
    return shutil.which("netchop") is not None


def netchop_columns(sequences, version: str = "0"):
    """Run the licensed NetChop 3.1 binary. version '0' = C-term, '1' = 20S.

    `sequences` are (name, protein_or_orf_sequence) pairs. Returns
    {name: [per-residue cleavage score]}. Raises if netchop is not installed:
    the caller must check netchop_available() and leave the columns empty, not
    substitute another model's score under a NetChop column name.
    """
    if not netchop_available():
        raise RuntimeError("netchop binary not on PATH; install the licensed "
                           "NetChop 3.1 distribution from DTU Health Tech")
    with tempfile.TemporaryDirectory() as td:
        fa = os.path.join(td, "in.fasta")
        with open(fa, "w") as fh:
            for n, s in sequences:
                fh.write(f">{n}\n{s}\n")
        out = subprocess.run(["netchop", "-v", version, fa],
                             capture_output=True, text=True, check=True).stdout
    scores, cur = {}, None
    for line in out.splitlines():
        m = re.match(r"^\s*(\d+)\s+([A-Z])\s+([.SP]*)\s+([0-9.]+)\s+(\S+)", line)
        if m:
            name = m.group(5)
            scores.setdefault(name, []).append(float(m.group(4)))
    return scores


# ------------------------------------------------------------------ ERAP1
#
# Grounded in Chang et al. PNAS 2005;102:17107 (the "molecular ruler"): ERAP1
# strongly prefers substrates 9-16 residues long, spares 8-9mers, and its
# activity depends on the substrate's C-terminal residue, favouring hydrophobic
# C-termini and binding peptides with charged C-termini poorly.
#
# This is a rule, not a trained predictor. It has three parts:
#
#  1. length. An 8- or 9-mer is at or below the length ERAP1 stops at, so it
#     is a stable end product. A 10- or 11-mer is still a substrate and is at
#     risk of being trimmed past the candidate.
#  2. C-terminal residue. A hydrophobic C-terminus makes the N-extended
#     precursor a good ERAP1 substrate, so the mature peptide can be reached by
#     trimming as well as by direct proteasomal cut. A charged C-terminus means
#     ERAP1 engages the precursor poorly and the peptide has to be cut out at
#     exactly the right place by the proteasome alone.
#  3. the residue after the N-terminus. ERAP1 cleaves poorly before proline, so
#     a peptide with proline at position 2 resists further trimming and is
#     protected once formed.
#
# The allotype modifier scales how strongly 1 and 3 apply: a hyperactive
# allotype trims harder, which protects nothing and destroys more 10-11mers; a
# hypoactive allotype leaves N-extended precursors intact. Nikopaschou et al.
# Immunology 2026;177:398 found allotypes 2 and 10 change the immunopeptidome
# mostly in abundance and length distribution rather than in which peptides
# appear, which is why this enters as a weight and never as a filter.

HYDROPHOBIC_CTERM = set("AVLIMFWYC")
CHARGED_CTERM = set("DEKR")

# rs30187 K528R and rs27044 Q730E, the two positions that carry most of the
# functional variation. 528K and 730Q are the high-activity residues.
def erap1_activity(rs30187: str | None = None, rs27044: str | None = None) -> float:
    """Per-patient activity multiplier, 1.0 = population average.

    Genotypes are given as the amino acid pair, e.g. 'K/K', 'K/R', 'R/R' for
    rs30187 and 'Q/Q', 'Q/E', 'E/E' for rs27044. Unknown returns 1.0 and the
    caller must record that the average was used.
    """
    def dose(g, high):
        if not g:
            return None
        g = g.upper().replace("|", "/").replace(",", "/")
        alleles = [a for a in g.split("/") if a]
        if not alleles:
            return None
        return sum(1 for a in alleles if a[0] == high) / len(alleles)
    d1 = dose(rs30187, "K")
    d2 = dose(rs27044, "Q")
    ds = [d for d in (d1, d2) if d is not None]
    if not ds:
        return 1.0
    # 0 high-activity alleles -> 0.75x, all high -> 1.25x. A deliberately
    # narrow range: the published effect is on peptide abundance, not on
    # presence, and a wider range would reorder a panel on two SNPs.
    return 0.75 + 0.5 * float(np.mean(ds))


def erap1_trim(peptide: str, activity: float = 1.0) -> float:
    """0-1 plausibility that this peptide's N-terminus survives ER trimming."""
    p = (peptide or "").upper()
    if len(p) < 8 or not set(p) <= set(AAS):
        return float("nan")
    s = 0.5
    # 1. length: 8-9mers are ERAP1's stopping point
    if len(p) <= 9:
        s += 0.20
    else:
        s -= 0.12 * (len(p) - 9) * activity
    # 2. the C-terminal residue is NOT scored here. See erap1_cterm_substrate:
    #    penalising a charged C-terminus inside this term would systematically
    #    down-rank the real ligands of A*03, A*11 and B*27 patients, whose
    #    alleles prefer exactly those residues, and the binding term already
    #    accounts for whether the allele accepts that C-terminus.
    # 3. proline at position 2 blocks further trimming
    if len(p) > 1 and p[1] == "P":
        s += 0.12 * activity
    # a hydrophobic or bulky P1 is a good ERAP1 site, so a peptide presenting
    # one is more exposed to being trimmed past
    if p[0] in "LMFWY":
        s -= 0.08 * activity
    return float(min(max(s, 0.0), 1.0))


# --------------------------------------------------------- signal peptides

def load_uniprot_signal(path: str):
    """gene symbol -> (has_signal_peptide, signal_end, has_transmembrane).

    `path` is the UniProt TSV with fields accession, gene_primary, ft_signal,
    ft_transmem, length. For genes in UniProt this replaces SignalP entirely;
    SignalP is only needed for ORFs that are not in UniProt, which is exactly
    the non-canonical classes.
    """
    import gzip
    op = gzip.open if path.endswith(".gz") else open
    out = {}
    with op(path, "rt") as fh:
        next(fh)
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 5 or not f[1]:
                continue
            sig = f[2].strip()
            end = None
            m = re.search(r"SIGNAL\s+\d+\.\.(\d+)", sig)
            if m:
                end = int(m.group(1))
            prev = out.get(f[1])
            rec = (bool(sig), end, bool(f[3].strip()))
            if prev is None or (rec[0] and not prev[0]):
                out[f[1]] = rec
    return out


def parse_signalp(path: str):
    """Parse SignalP 6.0 output (`prediction_results.txt`) -> {id: (flag, end)}."""
    out = {}
    with open(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 2:
                continue
            pred = f[1]
            end = None
            m = re.search(r"CS pos: (\d+)-(\d+)", line)
            if m:
                end = int(m.group(1))
            out[f[0]] = (pred != "OTHER", end)
    return out


def erap1_cterm_substrate(peptide: str) -> float:
    """Separate column: how good an ERAP1 substrate the N-extended precursor is.

    Chang 2005 found ERAP1 activity depends on the substrate's C-terminal
    residue, favouring hydrophobic and disfavouring charged C-termini. That is
    a statement about the trimming route, not about presentation: A*03, A*11 and
    B*27 present charged-C-terminus ligands routinely, and those peptides are
    simply generated by direct proteasomal cut rather than by trimming. Kept
    out of erap1_trim and reported on its own so that it informs a reading
    without reordering a panel.

    1.0 hydrophobic C-terminus (good trimming substrate), 0.5 other,
    0.0 charged (route (b) effectively closed; the peptide must be cut out
    exactly by the proteasome).
    """
    p = (peptide or "").upper()
    if not p or p[-1] not in AAS:
        return float("nan")
    if p[-1] in HYDROPHOBIC_CTERM:
        return 1.0
    if p[-1] in CHARGED_CTERM:
        return 0.0
    return 0.5


def load_proteome(path: str):
    """gene symbol -> protein sequence, from a UniProt FASTA (GN= field).

    Needed to locate a peptide inside its source protein, which is what decides
    whether it comes from the signal peptide or from the mature chain.
    """
    import gzip, re as _re
    op = gzip.open if path.endswith(".gz") else open
    seqs, name, buf = {}, None, []
    with op(path, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                if name and buf:
                    seqs.setdefault(name, "".join(buf))
                m = _re.search(r"\bGN=(\S+)", line)
                name = m.group(1) if m else None
                buf = []
            else:
                buf.append(line.strip())
    if name and buf:
        seqs.setdefault(name, "".join(buf))
    return seqs


def signal_peptide_origin(peptide: str, protein: str | None, sp_end: int | None):
    """Where in the protein the peptide sits, relative to the signal peptide.

    Returns (origin, start, n_occurrences):

      'signal'   entirely inside residues 1..sp_end. Cleaved by signal
                 peptidase and SPP, loaded without TAP, and C-terminal
                 proteasomal cleavage is genuinely not the constraint.
      'straddle' spans the signal-peptidase cleavage site. The mature N
                 terminus is made by SPP either way, so the constraint still
                 applies.
      'mature'   downstream of the signal peptide. The mature chain is
                 processed the ordinary way, largely by retrotranslocation back
                 into the cytosol and the proteasome, so C-terminal cleavage is
                 exactly the constraint.
      'unknown'  peptide not located in the protein, or no protein, or no
                 annotated signal-peptide end.

    A signal peptide is 20-30 residues of a protein averaging a few hundred, so
    switching the constraint off for every peptide of a signal-peptide-bearing
    protein, rather than for the ~5% that fall inside it, removes a penalty and
    therefore promotes rows up the ranking. 'unknown' must be treated as
    'mature': the conservative direction is to keep the constraint on.
    """
    p = (peptide or "").upper()
    if not protein or not p:
        return "unknown", None, 0
    n = protein.count(p)
    if n == 0:
        return "unknown", None, 0
    start = protein.find(p) + 1          # 1-based
    end = start + len(p) - 1
    if sp_end is None:
        return "unknown", start, n
    if end <= sp_end:
        return "signal", start, n
    if start <= sp_end < end:
        return "straddle", start, n
    return "mature", start, n


# ----------------------------------------------------- ProteaSMM (digest)
#
# A matched constitutive/immunoproteasome pair of position-specific scoring
# matrices from in-vitro digest data: ProteaSMM, Tenzer et al., Cell Mol Life
# Sci 2005;62:1025. Window of 10 residues, cleavage after window position 6,
# so six residues upstream (P6..P1) and four downstream (P1'..P4'), plus a
# constant. Score is an unbounded regression output, not a probability.
#
# This is NOT NetChop. NetChop's 20S and C-term networks are one in-vitro and
# one MHC-ligand model, so their difference confounds proteasome form with
# training data. ProteaSMM avoids that particular confound, but it does NOT
# isolate the proteasome form either: both ProteaSMM training sets contain the
# same casein digest made with the CONSTITUTIVE proteasome, and the only
# difference between them is which enolase digest was added. The authors say
# pure training sets "would obviously be preferable". Their Table 1 also has
# ProteaSMM-i outperforming ProteaSMM-c on constitutive digests (AUC 0.73 vs
# 0.71), so -i is partly just the better predictor. Read the difference as a
# tendency, not as a measurement of proteasome form.
#
# Matrices verified against figure 1 of the paper (full text, 2026-12-14):
# they ARE the published values, reparameterised so alanine is zero in each
# column with the shift folded into the offset, which leaves every window
# score unchanged. Offsets check out: 0.94 + sum(published A row) = 1.030 vs
# 1.03283 here, and 1.04 + 0.19 = 1.230 vs 1.23437. Cite Tenzer et al. for the
# values; epytope (BSD-3, Kohlbacher lab) is the machine-readable source.

PROTEASMM_WINDOW = 10
PROTEASMM_CLEAVAGE_POS = 6   # cleavage after this many window residues


def load_proteasmm(path: str):
    import json
    raw = json.load(open(path))
    out = {}
    for form, blocks in raw.items():
        out[form] = {int(k): v for k, v in blocks.items()}
    return out


def proteasmm_window(peptide: str, c_flank: str):
    """10-residue window around the peptide's C-terminal cleavage site."""
    p = (peptide or "").upper(); c = (c_flank or "").upper()
    up = PROTEASMM_CLEAVAGE_POS
    down = PROTEASMM_WINDOW - up
    if len(p) < up or len(c) < down:
        return None
    w = p[-up:] + c[:down]
    return w if set(w) <= set(AAS) else None


def proteasmm_score(window: str, mat: dict) -> float:
    s = mat.get(-1, {}).get("con", 0.0)
    for i, aa in enumerate(window):
        s += mat.get(i, {}).get(aa, 0.0)
    return float(s)


def load_fasta_by_id(path: str):
    """id -> sequence, keyed on the first whitespace-delimited header token.

    For ORF FASTAs, where the header is the orf_id rather than a UniProt entry
    with a GN= field. Kept separate from load_proteome so an ORF file cannot
    silently overwrite a gene-keyed entry.
    """
    import gzip
    op = gzip.open if path.endswith(".gz") else open
    out, name, buf = {}, None, []
    with op(path, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                if name and buf:
                    out.setdefault(name, "".join(buf))
                name = line[1:].split()[0].strip()
                buf = []
            else:
                buf.append(line.strip().upper())
    if name and buf:
        out.setdefault(name, "".join(buf))
    return out
