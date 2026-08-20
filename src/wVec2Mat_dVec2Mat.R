# ── Helper 1: list of w-vectors → w-matrix (n_species × n_individuals) ──────
# Each named vector in lst must be aligned to colnames(Smat).
# The function reindexes safely: species absent from Smat get zero weight.
wlist_to_wmat <- function(lst, Smat, category_label) {
  n_species <- ncol(Smat)
  sp_names  <- colnames(Smat)
  
  wmat <- matrix(0.0,
                 nrow     = n_species,
                 ncol     = length(lst),
                 dimnames = list(sp_names,
                                 paste0(category_label, "__", names(lst))))
  
  for (j in seq_along(lst)) {
    w_j    <- lst[[j]]                          # named numeric vector
    common <- intersect(sp_names, names(w_j))   # species present in both
    if (length(common) == 0L)
      warning(sprintf("Individual %s (%s): no species overlap with Smat columns.",
                      names(lst)[j], category_label))
    wmat[common, j] <- w_j[common]
  }
  wmat
}

# ── Helper 2: w-matrix → d-matrix via sensing matrix ────────────────────────
# d  =  Smat %*% w_mat
# Result: n_metabolic_modules (rows) × n_individuals (cols)
wmat_to_dvec_mat <- function(Smat, wmat) {
  # Safety check: row names of wmat must match col names of Smat
  stopifnot(identical(rownames(wmat), colnames(Smat)))
  as.matrix(Smat) %*% wmat
}
