#' Vectorise one SWmat matrix into a named numeric vector.
#'
#' @param mat   Numeric matrix (rows = KEGG IDs, cols = NCBI taxon IDs).
#'              Column names must NOT carry suffixes (_hat/_start/_ref) yet.
#' @param comp  Character(1). Component label: "hat", "start", or "ref".
#' @param indi  Character(1). Individual identifier (used in warnings only).
#' @return Named numeric vector. Names follow dGRNLR_<comp>_<keggID>_<taxonID>.
vectorise_smat <- function(mat, comp, indi = "") {

  kegg_ids  <- rownames(mat)   # e.g. "C00014"
  taxon_ids <- colnames(mat)   # e.g. "1034346"  (raw, no suffix)

  if (is.null(kegg_ids) || is.null(taxon_ids))
    stop(sprintf("[%s] Matrix for component '%s' is missing row/col names.", indi, comp))

  # Build the full name grid: for each (taxon, kegg) pair
  # (outer over columns so the vector runs taxon-major, matching as.vector(mat))
  feature_names <- as.vector(
    outer(kegg_ids, taxon_ids,
          FUN = function(k, t) paste("dGRNLR", comp, k, t, sep = "_"))
  )

  vec <- as.vector(mat)        # column-major unrolling, matches outer() above
  names(vec) <- feature_names

  # ── Naming sanity check ──────────────────────────────────────────────────
  # KEGG IDs  : compounds (C), glycans (G), drugs (D), reactions (R), etc. → [A-Z]\d+
  # Taxon IDs : NCBI numeric (e.g. 1034346)  OR  UniProt proteome (e.g. UP000008960)
  expected_pattern <- "^dGRNLR_(hat|start|ref)_[A-Z]\\d+_(\\d+|UP\\d+)$"
  bad <- which(!grepl(expected_pattern, names(vec)))
  if (length(bad) > 0) {
    warning(sprintf(
      "[%s | %s] %d feature name(s) do not match expected pattern. First bad: '%s'",
      indi, comp, length(bad), names(vec)[bad[1]]
    ))
  } else {
    cat(sprintf("  [%s | %s] %d features — naming OK.\n",
                indi, comp, length(vec)))
  }

  vec
}
