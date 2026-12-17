#!/usr/bin/env bash
# One-time setup. Creates a venv next to this file and fetches the MHCflurry models.
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PY="${PYTHON:-python3}"
"$PY" -m venv "$HERE/.venv"
"$HERE/.venv/bin/pip" install --upgrade pip -q
"$HERE/.venv/bin/pip" install -q -r "$HERE/tool/requirements.txt"
export MHCFLURRY_DOWNLOADS_DIR="${MHCFLURRY_DOWNLOADS_DIR:-$HERE/.mhcflurry}"
"$HERE/.venv/bin/mhcflurry-downloads" fetch models_class1_presentation
"$HERE/.venv/bin/python" "$HERE/tool/scripts/selftest.py"
"$HERE/.venv/bin/python" "$HERE/selftest_novel.py"
"$HERE/.venv/bin/python" "$HERE/selftest_variants.py"
echo "setup complete. MHCFLURRY_DOWNLOADS_DIR=$MHCFLURRY_DOWNLOADS_DIR"
