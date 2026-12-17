#!/usr/bin/env bash
# Push this tree to a GitHub repository you have already created, and turn on
# the documentation site.
#
#   bash push_to_github.sh OWNER [repo-name]
#   e.g. bash push_to_github.sh dhrititandon
#
# The repository is left exactly as private or public as you created it. This
# script never changes visibility. Read THIRD_PARTY.md before making it public:
# this tree contains the fitted model weights and the training peptides.
set -euo pipefail

OWNER="${1:?usage: bash push_to_github.sh OWNER [repo-name]}"
NAME="${2:-rare-ligand-rank}"

command -v gh >/dev/null || { echo "install the GitHub CLI first: https://cli.github.com"; exit 1; }
gh auth status >/dev/null 2>&1 || { echo "run: gh auth login"; exit 1; }

# OWNER is a placeholder in the documentation page; make the links real.
if grep -q 'OWNER/rare-ligand-rank' docs/index.html; then
  sed -i.bak "s|OWNER/rare-ligand-rank|$OWNER/$NAME|g" docs/index.html
  rm -f docs/index.html.bak
  echo "rewrote the placeholder links in docs/index.html"
fi

if [ ! -d .git ]; then
  git init -q
  git branch -M main
fi
git add -A
git commit -q -m "rare-ligand-rank: candidate generation and ranking pipeline" || {
  echo "nothing new to commit"; }
git remote remove origin 2>/dev/null || true
git remote add origin "https://github.com/$OWNER/$NAME.git"
git push -u origin main

gh api -X POST "repos/$OWNER/$NAME/pages" \
  -f 'source[branch]=main' -f 'source[path]=/docs' >/dev/null 2>&1 \
  && echo "Pages enabled: https://$OWNER.github.io/$NAME/" \
  || echo "enable Pages by hand: Settings > Pages > branch main, folder /docs"

echo
echo "Pushed to https://github.com/$OWNER/$NAME"
echo "Visibility unchanged. Read THIRD_PARTY.md before making it public."
