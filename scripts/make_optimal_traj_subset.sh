#!/usr/bin/env bash
# ──────────────────────────────────────────────────────────────────────────────
# Copy the "optimal trajectories" subset of the deconvolution results
# (one healthy -> CRC pair per healthy individual, lowest predErr) from the full
# results folder into the GitHub repository, with a manifest and checksums.
#
# Usage:
#   bash make_optimal_traj_subset.sh          # dry run: shows what would be copied
#   bash make_optimal_traj_subset.sh --go     # copies
# ──────────────────────────────────────────────────────────────────────────────
set -euo pipefail

PROJ=~/deconvolve_github_persicomaria
SRC_RES="$PROJ/testing_fullVignette_dcvltn_project/data/dcvltn_results_2Oct2026"
PAIRS_RDS="$PROJ/testing_fullVignette_dcvltn_project/data/mofa_runs_5Oct2026/predErr_pairs_5Oct2026.rds"
DEST="$PROJ/deconvolve_FULLvignette/data/optimal_traj_dcvltn_res"

MANIFEST="$DEST/optimal_pairs_manifest.csv"   # hea, pat, predErr, file
FILELIST="$(mktemp)"
trap 'rm -f "$FILELIST"' EXIT

[[ -d "$SRC_RES"   ]] || { echo "Results folder not found: $SRC_RES"; exit 1; }
[[ -f "$PAIRS_RDS" ]] || { echo "predErr cache not found: $PAIRS_RDS"; exit 1; }
mkdir -p "$DEST"

# ── 1. Optimal pair per healthy individual, same rule as the MOFA document ────
#       (lowest predErr; ties broken by order, as slice_min(with_ties = FALSE))
Rscript --vanilla - "$PAIRS_RDS" "$MANIFEST" "$FILELIST" <<'EOF'
args  <- commandArgs(trailingOnly = TRUE)
pairs <- readRDS(args[1])
best  <- do.call(rbind, lapply(split(pairs, pairs$hea),
                               function(d) d[which.min(d$predErr), ]))
best  <- best[order(best$predErr), ]
best$file <- sprintf("dcvltn_reverseB_%s_%s.rda", best$hea, best$pat)
stopifnot(nrow(best) == length(unique(pairs$hea)))
write.csv(best[, c("hea", "pat", "predErr", "file")], args[2], row.names = FALSE)
writeLines(best$file, args[3])
cat(sprintf("%d optimal pairs, landing on %d CRC patients\n",
            nrow(best), length(unique(best$pat))))
EOF

# All listed files must exist in the full results folder
missing=0
while read -r f; do
  [[ -f "$SRC_RES/$f" ]] || { echo "MISSING: $f"; missing=1; }
done < "$FILELIST"
(( missing == 0 )) || { echo "Some files are missing, nothing copied."; exit 1; }

# ── 2. Copy (dry run unless --go) ─────────────────────────────────────────────
if [[ "${1:-}" == "--go" ]]; then
  rsync -av --files-from="$FILELIST" "$SRC_RES/" "$DEST/"
  # Checksums, so the GitHub copy can be checked against the Figshare archive
  ( cd "$DEST" && md5sum $(cat "$FILELIST") > optimal_pairs_md5.txt )
  echo "Copied $(wc -l < "$FILELIST") files to $DEST"
  du -sh "$DEST"
else
  rsync -avn --files-from="$FILELIST" "$SRC_RES/" "$DEST/"
  echo "Dry run only. Re-run with --go to copy."
fi
