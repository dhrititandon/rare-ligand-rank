#!/usr/bin/env bash
#SBATCH --job-name=rare-ligand-rank
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --output=rare-ligand-rank-%j.out
# Usage: sbatch run_slurm.sh /path/to/your_candidates.tsv [out_dir]
# For the GTF pipeline, copy this file and swap the last command for
# run_pipeline.py with your --gtf/--reference-gtf/--genome/--proteome/--tpm,
# and raise --time: tiling the annotated proteome dominates the runtime.
# Run setup.sh once, on a node with outbound network, before submitting.
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
IN="${1:?give the path to your candidate table}"
OUTDIR="${2:-$HERE/results}"
export MHCFLURRY_DOWNLOADS_DIR="${MHCFLURRY_DOWNLOADS_DIR:-$HERE/.mhcflurry}"
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-4}"
PY="$HERE/.venv/bin/python"
[ -x "$PY" ] || PY="$(command -v python3)"
"$PY" "$HERE/tool/scripts/selftest.py"
"$PY" "$HERE/rank_candidates.py" --input "$IN" --out-dir "$OUTDIR"
echo "done. ranked_blindspot.tsv, ranked_presence.tsv, the top-N tables and"
echo "run_report.txt are in $OUTDIR"
