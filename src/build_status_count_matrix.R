## ============================================================================
##  build_status_count_matrix()
##
##  For each taxon, count in how many trajectories it fell into each status
##  category. Returns a wide taxon x status integer matrix (columns in the
##  order given by `statuses`).
##
##  By default restricted to the four "active" categories (A increased,
##  B decreased, C extra, D removed) -- "no_change" is deliberately excluded
##  since it isn't informative for this count heatmap and would otherwise
##  dominate every row.
##
##  Rows where every requested status count is zero are dropped (consistent
##  with Heatmaps A/B: no all-zero / blank rows in the plotted heatmap).
## ============================================================================

build_status_count_matrix <- function(combined,
                                       statuses = c("increased", "decreased",
                                                     "extra", "removed"),
                                       drop_zero_rows = TRUE) {

  hits <- combined[combined$status %in% statuses, c("taxon", "status")]
  hits$n <- 1L

  if (nrow(hits) == 0) {
    mat <- matrix(0L, 0, length(statuses), dimnames = list(NULL, statuses))
    return(mat)
  }

  cnt <- aggregate(n ~ taxon + status, data = hits, FUN = sum)
  mat <- long_to_matrix(cnt, "taxon", "status", "n", fill = 0L)
  mat <- as.data.frame(mat)

  ## Ensure all requested columns exist, in the requested order
  for (col in statuses) if (!col %in% names(mat)) mat[[col]] <- 0L
  mat <- as.matrix(mat[, statuses, drop = FALSE])

  if (drop_zero_rows) {
    mat <- mat[rowSums(mat) > 0, , drop = FALSE]
  }
  mat
}
