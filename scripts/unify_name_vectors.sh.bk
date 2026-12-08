#!/usr/bin/env bash
# ──────────────────────────────────────────────────────────────────────────────
# Unify the names of the annotation vectors across the repository:
#   files   : newNAMS.rda, CHEMnamsKEGGCMPD.rda
#   objects : newNAMS, newNAMS_inv, CHEMnamsKEGGCMPD, CHEMnamsKEGGCMPD_inv
#
# Usage (from anywhere):
#   bash unify_name_vectors.sh --scan     # lists every variant found, changes nothing
#   bash unify_name_vectors.sh --apply    # rewrites the files (git tree must be clean)
#
# Only source files are edited (.qmd, .R, .Rmd). Rendered .md/.html files are
# not touched: re-render them afterwards. The .rda files themselves are NOT
# changed by this script (see the R step in the instructions).
# ──────────────────────────────────────────────────────────────────────────────
set -euo pipefail

REPO="${REPO:-$HOME/deconvolve_github_persicomaria/deconvolve_FULLvignette}"
MODE="${1:---scan}"

# ── Renaming table: OLD (regular expression) | NEW ───────────────────────────
# Applied in this order, as whole words. Edit it after looking at --scan.
# File names first, then object names.
MAP=(
  'newNAMSnewNAMSinv\.rda|newNAMS.rda'
  'newNAMS_updated_inv\.rda|newNAMS.rda'
  'CHEMnamsKEGGCMPDwithGlycansWithInv\.rda|CHEMnamsKEGGCMPD.rda'
  'CHEMnamsKEGGCMPD_inv_new\.rda|CHEMnamsKEGGCMPD.rda'
  'newNAMSinv|newNAMS_inv'
  'CHEMnamsKEGGCMPDinv|CHEMnamsKEGGCMPD_inv'
)

cd "$REPO"
mapfile -d '' FILES < <(find . -type f \( -name '*.qmd' -o -name '*.R' -o -name '*.Rmd' \) \
                          -not -path './.git/*' -not -path '*/renv/*' -print0)
echo "Repository: $REPO   (${#FILES[@]} source files)"

case "$MODE" in
  --scan)
    echo
    echo "── Every name variant found (count  name) ───────────────────────────"
    grep -ohE '\b(newNAMS|CHEMnams)[A-Za-z0-9_]*(\.rda|\.rdata)?\b' "${FILES[@]}" \
      | sort | uniq -c | sort -rn
    echo
    echo "── Where each variant appears ───────────────────────────────────────"
    grep -nE '\b(newNAMS|CHEMnams)[A-Za-z0-9_]*' "${FILES[@]}" | sed 's/^\.\///'
    echo
    echo "Check the renaming table (MAP) at the top of this script, then run --apply."
    ;;

  --apply)
    if [[ -n "$(git status --porcelain)" ]]; then
      echo "The working tree is not clean: commit or stash first, so every change"
      echo "of this script can be reviewed (git diff) and undone (git checkout .)."
      exit 1
    fi
    sed_args=()
    for pair in "${MAP[@]}"; do
      old="${pair%%|*}"; new="${pair##*|}"
      sed_args+=(-e "s/\\b${old}\\b/${new}/g")
    done
    sed -E -i "${sed_args[@]}" "${FILES[@]}"
    echo
    git --no-pager diff --stat
    echo
    echo "Review with: git diff        Undo with: git checkout ."
    ;;

  *)
    echo "Usage: $0 --scan | --apply"; exit 1 ;;
esac
