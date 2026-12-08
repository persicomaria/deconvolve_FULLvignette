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
  'newNAMS_updated-[0-9-]+\.rda|newNAMS.rda'
  'newNAMS_updated_inv|newNAMS_inv'
  'newNAMS_updated|newNAMS'
  'newNAMSinv|newNAMS_inv'
  'CHEMnamsKEGGCMPDinv|CHEMnamsKEGGCMPD_inv'
  'CHEMnamsKEGGCMPD_new|CHEMnamsKEGGCMPD'
)

# Final names: anything else matching newNAMS* / CHEMnams* is reported as NOT HANDLED
CANONICAL='^(newNAMS|newNAMS_inv|CHEMnamsKEGGCMPD|CHEMnamsKEGGCMPD_inv|newNAMS\.rda|CHEMnamsKEGGCMPD\.rda)$'

cd "$REPO"

# Variants still present that are neither final names nor covered by MAP
unhandled() {
  grep -ohE '\b(newNAMS|CHEMnams)[A-Za-z0-9_]*(\.rda|\.rdata)?\b' "${FILES[@]}" | sort -u |
  while read -r name; do
    [[ "$name" =~ $CANONICAL ]] && continue
    covered=0
    for pair in "${MAP[@]}"; do [[ "$name" =~ ^${pair%%|*}$ ]] && covered=1; done
    (( covered )) || echo "$name"
  done
}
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
    left="$(unhandled)"
    if [[ -n "$left" ]]; then
      echo "── NOT HANDLED by the renaming table (add them to MAP before --apply) ──"
      echo "$left" | sed 's/^/  /'
      echo
    fi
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
    left="$(unhandled)"
    if [[ -n "$left" ]]; then
      echo "WARNING: names still not unified (not in MAP):"
      echo "$left" | sed 's/^/  /'
      grep -nE "\\b($(echo "$left" | paste -sd'|'))\\b" "${FILES[@]}" | sed 's/^\.\///;s/^/    /'
      echo
    fi
    echo "Review with: git diff        Undo with: git checkout ."
    ;;

  *)
    echo "Usage: $0 --scan | --apply"; exit 1 ;;
esac
