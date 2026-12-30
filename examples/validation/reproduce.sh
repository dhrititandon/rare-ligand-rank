#!/usr/bin/env bash
# Reproduce the published-peptide validation in this directory.
#
# Needs the tool installed (../../setup.sh) and a reference proteome for the
# self background:
#   python ../../tool/scripts/fetch_proteome.py proteome/human.fasta.gz
#
# Every run here is a peptide-list run, so no transcript table is involved and
# the abundance term is 1 for every peptide alike; the runs say so themselves.
# About 20 minutes on four cores, nearly all of it the three background runs.
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="$(cd "$HERE/../.." && pwd)"
PY="$ROOT/.venv/bin/python"
PROTEOME="${PROTEOME:-$HERE/proteome/human.fasta.gz}"
export MHCFLURRY_DOWNLOADS_DIR="${MHCFLURRY_DOWNLOADS_DIR:-$ROOT/.mhcflurry}"

MSKHN1="HLA-A*02:01,HLA-A*26:01,HLA-B*35:01,HLA-B*38:01,HLA-C*04:01,HLA-C*12:03"
ACCM9="HLA-A*02:01"
HCT116="HLA-A*01:01,HLA-A*02:01,HLA-B*18:01,HLA-B*40:01,HLA-B*45:01,HLA-C*05:01,HLA-C*07:01"

mkdir -p "$HERE/outputs" "$HERE/work"
cd "$ROOT/tool"

# --- the self background ----------------------------------------------------
if [ ! -s "$HERE/inputs/background_self_9mer_60k.txt" ]; then
  if [ ! -s "$PROTEOME" ]; then
    echo "no proteome at $PROTEOME; see the header of this script" >&2
    exit 1
  fi
  "$PY" "$HERE/make_background.py" "$PROTEOME" \
      "$HERE/inputs/background_self_9mer_60k.txt" --n 60000 --length 9 --seed 20231
fi
head -20000 "$HERE/inputs/background_self_9mer_60k.txt" \
    > "$HERE/inputs/background_self_9mer_20k.txt"

# --- arm 1: MYB-NFIB in ACC patient ACC_M9 ----------------------------------
# QFIDSSWYL is dextramer- and IFN-gamma-positive in that patient, on A*02:01.
"$PY" -m rareligand.cli --alleles "$ACCM9" \
  --peptides "$HERE/inputs/MYB-NFIB_junction_8to11.txt" \
  --out      "$HERE/outputs/accm9_myb_nfib_junction.tsv"

# --- arm 2: DEK-AFF2 in HNSCC patient MSK-HN1, full 6-allele type -----------
# DKESEEEVS is IFN-gamma- and CD137-positive, on C*04:01 / C*12:03.
"$PY" -m rareligand.cli --alleles "$MSKHN1" \
  --peptides "$HERE/inputs/DEK-AFF2_junction_8to11.txt" \
  --out      "$HERE/outputs/mskhn1_dek_aff2_junction.tsv"

# --- the same peptides again, ranked inside the self background -------------
# The validated peptides are concatenated onto the background and scored in
# one run, so their rank is against peptides scored under identical settings.
sort -u "$HERE/inputs/background_self_9mer_60k.txt" \
        "$HERE/inputs/MYB-NFIB_junction_9mer.txt"  > "$HERE/work/bg_mybnfib.txt"
sort -u "$HERE/inputs/background_self_9mer_60k.txt" \
        "$HERE/inputs/DEK-AFF2_junction_9mer.txt"  > "$HERE/work/bg_dekaff2.txt"
sort -u "$HERE/inputs/background_self_9mer_20k.txt" \
        "$HERE/inputs/hct116_lncrna_observed_8to11.txt" > "$HERE/work/bg_hct116.txt"

"$PY" -m rareligand.cli --alleles "$ACCM9" \
  --peptides "$HERE/work/bg_mybnfib.txt" --out "$HERE/work/bg_accm9_a0201.tsv"
"$PY" -m rareligand.cli --alleles "$MSKHN1" \
  --peptides "$HERE/work/bg_dekaff2.txt" --out "$HERE/work/bg_mskhn1_6allele.tsv"
"$PY" -m rareligand.cli --alleles "$HCT116" \
  --peptides "$HERE/work/bg_hct116.txt" --out "$HERE/work/bg_hct116_7allele.tsv"

# --- collect the percentiles ------------------------------------------------
"$PY" "$HERE/summarise.py" --work "$HERE/work" --inputs "$HERE/inputs" \
  --out "$HERE/outputs/background_percentiles.tsv"

echo
echo "rankings  -> $HERE/outputs"
echo "big background TSVs -> $HERE/work (not committed)"
