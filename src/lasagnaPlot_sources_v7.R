# =============================================================================
# lasagnaPlot_sources_v6.R
#
# Internal helper functions shared by customizeInput2LasagnaPlot() and
# drawLasagna().  Source this file before the other two.
#
# Functions defined here (all prefixed with "."):
#   .symlog()            — signed log10 transform
#   .suggest_k()         — auto-tune cluster count
#   .make_colFun()       — shared colour-ramp function
#   .strip_suffix()      — remove _hat/_start/_ref (used by drawLasagnaByFactorSubgroups)
#   .row_clust_cosine()  — cosine-distance hclust
#   %||%                 — NULL-coalescing operator
#
# Also included:
#   drawLasagnaByFactorSubgroups() — the supplementary-figure variant that
#     keeps all panels in one heatmap split by factor level.
#   alignTwoLasagnaMatrices()      — zero-pads two curated sample matrices
#     onto a common union of bacteria (and optionally metabolites), so two
#     samples (e.g. two patients) can be displayed with the same row set
#     for side-by-side comparison.
#
# Dependencies: ComplexHeatmap, circlize, RColorBrewer, grid, lsa,
#               dendextend, stringr
#
# Authors: Maria Persico et al.
# Last modified: 2026-06
# =============================================================================


# =============================================================================
# INTERNAL HELPERS
# =============================================================================

#' Symlog transform  (sign(x) * log10(1 + |x| / a))
#'
#' @param x  Numeric vector / matrix.
#' @param a  Transition parameter (default 0.01).
#' @return   Transformed object of the same class as \code{x}.
.symlog <- function(x, a = 0.01) sign(x) * log10(1 + abs(x) / a)


#' Suggest a sensible number of clusters given a matrix row-count
#'
#' Rule of thumb: k ≈ sqrt(n / 2), clamped to [2, max_k].
#'
#' @param n      Number of rows (bacteria) or columns (metabolites).
#' @param max_k  Hard upper bound (default 12).
#' @return Integer number of clusters.
.suggest_k <- function(n, max_k = 12L) {
  max(2L, min(max_k, as.integer(round(sqrt(n / 2)))))
}


#' Standard color palette + color function used by all heatmaps
#'
#' @param breaks_vec Numeric vector of break points (original space).
#' @return A \code{colorRamp2} function.
.make_colFun <- function(breaks_vec = c(-5000, -2000, -1000, -500, -100,
                                        -50, -10, -1, -0.1, 0, 0.1, 1,
                                        10, 50, 100, 500, 1000, 2000, 5000)) {
  t_breaks      <- .symlog(breaks_vec)
  colorsFun     <- colorRampPalette(c(
    "navy", "blue", "aquamarine", "green", "grey50", "grey80",
    "white", "white", "white",
    "yellow", "gold", "orange", "violetred1", "magenta", "brown"
  ))
  color.palette <- colorsFun(n = length(breaks_vec))
  circlize::colorRamp2(t_breaks, color.palette)
}


#' Strip the "_hat" / "_start" / "_ref" suffix from a character vector
#'
#' Uses the LAST underscore so that taxon IDs containing underscores are
#' handled correctly (e.g. "Bact_A_hat" → "Bact_A").
#'
#' @param x Character vector of row-names.
#' @return Character vector without suffix.
.strip_suffix <- function(x) sub("_[^_]+$", "", x)


#' Cosine-distance hierarchical clustering of matrix rows
#'
#' @param mat Numeric matrix (bacteria × metabolites).
#' @return An \code{hclust} object.
.row_clust_cosine <- function(mat) {
  sim <- lsa::cosine(t(mat))
  sim[is.nan(sim)] <- 0
  hclust(as.dist(1 - sim))
}


# NULL-coalescing operator (base R polyfill) ----------------------------------
`%||%` <- function(a, b) if (!is.null(a)) a else b


# =============================================================================
# FUNCTION: alignTwoLasagnaMatrices
# =============================================================================

#' Zero-pad two curated input matrices onto a common union of bacteria
#' (and, optionally, metabolites) so that two Lasagna Plots — e.g. one per
#' patient/sample — can be compared side by side with the same rows.
#'
#' Use case: you ran customizeInput2LasagnaPlot(useExactlyProvidedMatrix =
#' TRUE) separately for two samples (e.g. "hea27_pat6" and "hea27_pat19"),
#' each producing its own \code{inputData} (bacteria x metabolites, rownames
#' suffixed "_hat"/"_start"/"_ref"). Those two matrices likely do NOT contain
#' the same bacteria — each curated matrix only has whatever rows were
#' originally hand-picked for that sample. This function takes the union of
#' bacteria (by bare ID, ignoring suffix) across both, and zero-pads each
#' matrix so every bacterium present in EITHER sample appears in BOTH —
#' using the exact same zero-padding convention already used internally by
#' drawLasagna() for the start/hat/ref split (a missing row means "this
#' bacterium had no weight in that slice", which is the correct biological
#' default, not an arbitrary filler).
#'
#' IMPORTANT — what this does and does not do:
#'   • It does NOT invent biological data. A zero-padded row means "this
#'     bacterium was absent from this sample's curated selection", which
#'     will render as a flat/empty row in that sample's plot. That absence
#'     is itself informative for a reader comparing two panels, but make
#'     sure your figure legend says so explicitly.
#'   • Row suffix combinations are respected: if a bacterium is missing
#'     entirely from sample B, it gets all three of _start/_hat/_ref padded
#'     with zero. If it's only missing ONE suffix in a sample where the
#'     other two are present (e.g. has _hat and _start but not _ref), only
#'     the missing suffix is padded — existing data for that bacterium is
#'     never overwritten.
#'   • Metabolite (column) alignment is also handled — see align_metabs.
#'
#' @param inputData_A First sample's matrix (e.g. prep_pat6$inputData).
#' @param inputData_B Second sample's matrix (e.g. prep_pat19$inputData).
#' @param align_metabs Logical (default TRUE). If TRUE, also union the two
#'   matrices' metabolite columns and zero-pad missing columns in each, so
#'   both matrices end up with identical row AND column sets. If FALSE,
#'   only bacteria (rows) are aligned; the two matrices may still have
#'   different metabolite columns — only do this if you intend to handle
#'   column alignment yourself (e.g. you already used the same `cmpds` for
#'   both samples upstream in customizeInput2LasagnaPlot).
#' @param labelText_A,labelText_B Optional labels used only in console
#'   messages, to make the padding report readable.
#'
#' @return Named list:
#'   $inputData_A — sample A's matrix, padded onto the union of bacteria
#'     (and metabolites if align_metabs = TRUE).
#'   $inputData_B — sample B's matrix, same treatment.
#'   $all_bacteria — character vector, union of bare bacteria IDs across
#'     both samples (no suffix).
#'   $padded_in_A  — bare bacteria IDs that existed in B but were zero-added
#'     to A.
#'   $padded_in_B  — bare bacteria IDs that existed in A but were zero-added
#'     to B.
#'
#' @examples
#' aligned <- alignTwoLasagnaMatrices(
#'   inputData_A   = prep_pat6$inputData,
#'   inputData_B   = prep_pat19$inputData,
#'   align_metabs  = TRUE,
#'   labelText_A   = "hea27_pat6",
#'   labelText_B   = "hea27_pat19"
#' )
#'
#' res_pat6 <- drawLasagna(
#'   inputData                      = aligned$inputData_A,
#'   whichBranch                    = "useExactlyProvidedMatrix",
#'   finalSelectionOfBactCategories = prep_pat6$finalSelectionOfBactCategories,
#'   zoomInMetabs                   = xmetabs_hea27_pat6,
#'   zoomInBacts                    = bacts_hea27_pat6,
#'   deconvoluteRes                 = deconvoluteRes_hea27_pat6,
#'   labelText                      = "hea27_pat6_aligned",
#'   newNAMS                        = newNAMS,
#'   CHEMnamsKEGGCMPD                = CHEMnamsKEGGCMPD,
#'   width_per_cell                  = 8,
#'   height_per_cell                 = 3
#' )
#'
#' res_pat19 <- drawLasagna(
#'   inputData                      = aligned$inputData_B,
#'   whichBranch                    = "useExactlyProvidedMatrix",
#'   finalSelectionOfBactCategories = prep_pat19$finalSelectionOfBactCategories,
#'   zoomInMetabs                   = xmetabs_hea27_pat19,
#'   zoomInBacts                    = bacts_hea27_pat19,
#'   deconvoluteRes                 = deconvoluteRes_hea27_pat19,
#'   labelText                      = "hea27_pat19_aligned",
#'   newNAMS                        = newNAMS,
#'   CHEMnamsKEGGCMPD                = CHEMnamsKEGGCMPD,
#'   width_per_cell                  = 8,
#'   height_per_cell                 = 3
#' )
#' # res_pat6 and res_pat19 now show the SAME set of bacteria (rows), in
#' # whatever order drawLasagna's internal clustering puts them — note that
#' # row ORDER is determined independently per call (each call re-clusters),
#' # so matching rows will likely NOT be on the same visual line across the
#' # two PDFs unless you also fix row order — see note below the function.
#'
#' @export
alignTwoLasagnaMatrices <- function(inputData_A,
                                    inputData_B,
                                    align_metabs = TRUE,
                                    labelText_A  = "A",
                                    labelText_B  = "B") {

  .bare <- .strip_suffix
  .sfx_of <- function(x) sub(".*_", "", x)

  # ---- bacteria (row) union --------------------------------------------------
  bare_A <- .bare(rownames(inputData_A))
  bare_B <- .bare(rownames(inputData_B))
  all_bacteria <- union(bare_A, bare_B)

  padded_in_A <- setdiff(unique(bare_B), unique(bare_A))
  padded_in_B <- setdiff(unique(bare_A), unique(bare_B))

  cat("alignTwoLasagnaMatrices: ", length(all_bacteria),
      " unique bacteria across both samples.\n")
  if (length(padded_in_A) > 0)
    cat("  Zero-padding ", length(padded_in_A), " bacteria into ",
        labelText_A, " (present only in ", labelText_B, "): ",
        paste(padded_in_A, collapse = ", "), "\n", sep = "")
  if (length(padded_in_B) > 0)
    cat("  Zero-padding ", length(padded_in_B), " bacteria into ",
        labelText_B, " (present only in ", labelText_A, "): ",
        paste(padded_in_B, collapse = ", "), "\n", sep = "")

  # ---- metabolite (column) union, optional -----------------------------------
  if (align_metabs) {
    all_metabs <- union(colnames(inputData_A), colnames(inputData_B))
    missing_cols_A <- setdiff(all_metabs, colnames(inputData_A))
    missing_cols_B <- setdiff(all_metabs, colnames(inputData_B))
    if (length(missing_cols_A) > 0)
      cat("  Zero-padding ", length(missing_cols_A), " metabolite column(s) ",
          "into ", labelText_A, ": ",
          paste(missing_cols_A, collapse = ", "), "\n", sep = "")
    if (length(missing_cols_B) > 0)
      cat("  Zero-padding ", length(missing_cols_B), " metabolite column(s) ",
          "into ", labelText_B, ": ",
          paste(missing_cols_B, collapse = ", "), "\n", sep = "")
  } else {
    all_metabs <- NULL  # signals "leave columns as-is" below
  }

  # ---- per-matrix padding: rows (per suffix) + optional columns -------------
  .pad_one <- function(mat, all_ids, all_cols) {
    present_suffixes <- unique(.sfx_of(rownames(mat)))
    # pad rows: for each suffix already used in this matrix, add any missing
    # bacterium with a zero row of that same suffix. This preserves existing
    # _hat/_start/_ref rows untouched and never overwrites real data.
    for (sfx in present_suffixes) {
      have    <- .bare(rownames(mat)[.sfx_of(rownames(mat)) == sfx])
      missing <- setdiff(all_ids, have)
      if (length(missing) > 0) {
        zm <- matrix(0, nrow = length(missing), ncol = ncol(mat),
                     dimnames = list(paste0(missing, "_", sfx), colnames(mat)))
        mat <- rbind(mat, zm)
      }
    }
    # pad columns (metabolites), if requested
    if (!is.null(all_cols)) {
      missing_cols <- setdiff(all_cols, colnames(mat))
      if (length(missing_cols) > 0) {
        zc <- matrix(0, nrow = nrow(mat), ncol = length(missing_cols),
                     dimnames = list(rownames(mat), missing_cols))
        mat <- cbind(mat, zc)
      }
      mat <- mat[, all_cols, drop = FALSE]
    }
    mat
  }

  inputData_A_aligned <- .pad_one(inputData_A, all_bacteria, all_metabs)
  inputData_B_aligned <- .pad_one(inputData_B, all_bacteria, all_metabs)

  # preserve suggested_nClBact / suggested_nClCPDS attributes, recomputed
  # for the new (larger) dimensions rather than carried over stale
  attr(inputData_A_aligned, "suggested_nClBact") <- .suggest_k(nrow(inputData_A_aligned))
  attr(inputData_A_aligned, "suggested_nClCPDS") <- .suggest_k(ncol(inputData_A_aligned))
  attr(inputData_B_aligned, "suggested_nClBact") <- .suggest_k(nrow(inputData_B_aligned))
  attr(inputData_B_aligned, "suggested_nClCPDS") <- .suggest_k(ncol(inputData_B_aligned))

  list(
    inputData_A  = inputData_A_aligned,
    inputData_B  = inputData_B_aligned,
    all_bacteria = all_bacteria,
    padded_in_A  = padded_in_A,
    padded_in_B  = padded_in_B
  )
}

# NOTE on row ORDER across the two resulting plots:
# drawLasagna() re-clusters rows independently every time it's called (via
# .row_clust_cosine on whichever matrix it receives), so aligning the SET of
# bacteria across both samples (this function) does not guarantee they land
# on the same visual row position in both PDFs — clustering on different
# underlying values can produce a different order even for an identical row
# set. If you need bacterium-for-bacterium row alignment across the two
# figures (e.g. for a reader scanning horizontally between two panels),
# you have two options:
#   1. Fix row order manually: after alignTwoLasagnaMatrices(), reorder both
#      matrices' rows identically (e.g. alphabetically by bare ID, or by
#      clustering ONE of them and applying that same order to both) before
#      passing to drawLasagna. This requires a small modification to
#      drawLasagna to accept a pre-computed row order instead of always
#      re-clustering — ask if you want this added.
#   2. Accept independent clustering per panel and rely on the (identical)
#      row LABELS plus color-coding to let the reader match bacteria
#      across the two figures, rather than relying on row position.


# =============================================================================
# FUNCTION: drawLasagnaByFactorSubgroups
# =============================================================================

#' Draw Lasagna Plot with rows split by biological factor sub-groups
#'
#' An alternative to \code{drawLasagna} (defined in draw_horizontalHM_Fig3A.v6.R)
#' that keeps start / hat / ref rows together in a single heatmap, split by
#' \code{factorCategories}, using hierarchical clustering derived from cosine
#' distance.  Two PDF variants are produced: one with purely data-driven row
#' clustering, one with rows split by the factor levels (start, hat, ref).
#'
#' Row-label coloring and UPPER-CASE rendering follow the same rules as
#' \code{drawLasagna}:
#' \itemize{
#'   \item Bacteria in \code{zoomInBacts} that are present in the displayed set
#'     → UPPER CASE, bold, sub-group color retained.
#'   \item Metabolites in \code{zoomInMetabs} NOT in \code{finalSelectionOfMetabs}
#'     → RED.
#' }
#'
#' @inheritParams drawLasagna
#' @param finalSelectionOfMetabs Character vector of metabolite IDs to display.
#'
#' @return Named list with \code{hmD1} (clustered) and \code{hmD2} (factor-split).
#'
#' @export
drawLasagnaByFactorSubgroups <- function(inputData,
                                         finalSelectionOfBactCategories,
                                         finalSelectionOfMetabs,
                                         zoomInMetabs,
                                         zoomInBacts,
                                         deconvoluteRes,
                                         nClBact         = NULL,
                                         nClCPDS         = NULL,
                                         labelText       = " ",
                                         newNAMS,
                                         CHEMnamsKEGGCMPD,
                                         width_per_cell  = 3,
                                         height_per_cell = 6,
                                         sample_size     = NULL) {

  library(stringr)
  library(lsa)
  library(circlize)
  library(dendextend)
  library(ComplexHeatmap)

  n_bact  <- nrow(inputData)
  n_metab <- ncol(inputData)

  # ---- auto-tune cluster numbers -------------------------------------------
  if (is.null(nClBact)) {
    nClBact <- attr(inputData, "suggested_nClBact") %||% .suggest_k(n_bact)
    message("Auto-selected nClBact = ", nClBact)
  }
  if (is.null(nClCPDS)) {
    nClCPDS <- attr(inputData, "suggested_nClCPDS") %||% .suggest_k(n_metab)
    message("Auto-selected nClCPDS = ", nClCPDS)
  }
  nClBact <- as.integer(nClBact)
  nClCPDS <- as.integer(nClCPDS)

  # ---- color setup ---------------------------------------------------------
  breaks_vec    <- c(-5000, -2000, -1000, -500, -100, -50, -10, -1, -0.1,
                     0, 0.1, 1, 10, 50, 100, 500, 1000, 2000, 5000)
  t_breaks      <- .symlog(breaks_vec)
  define_colFun <- .make_colFun(breaks_vec)

  # ---- deconvolution weights -----------------------------------------------
  wHat    <- setNames(as.vector(deconvoluteRes$wHat), names(deconvoluteRes$wHat))
  wstart  <- deconvoluteRes$wStart
  wref    <- deconvoluteRes$wRef
  predErr <- round(deconvoluteRes$predErr, 2)

  dref    <- deconvoluteRes$dRef
  dHat    <- deconvoluteRes$dHat
  dstart  <- deconvoluteRes$dStart

  # ---- clustering -----------------------------------------------------------
  sim_mat <- lsa::cosine(t(inputData))
  sim_mat[is.nan(sim_mat)] <- 0
  bacteria.clust <- hclust(as.dist(1 - sim_mat))
  dend           <- dendextend::color_branches(as.dendrogram(bacteria.clust),
                                               k = nClBact)

  cmpds.clust <- hclust(dist(t(inputData)))
  dendcpd     <- dendextend::color_branches(as.dendrogram(cmpds.clust),
                                            k = nClCPDS)

  # ---- row barplot annotation -----------------------------------------------
  # Use .strip_suffix (last-underscore) so multi-part IDs are handled correctly
  bare_ids  <- .strip_suffix(rownames(inputData))
  suffixes  <- sub(".*_", "", rownames(inputData))

  tmpVec2wRefBARPLOT.full   <-
    tmpVec2wHatBARPLOT.full <-
    tmpVec2wStartBARPLOT.full <- rep(0, nrow(inputData))
  names(tmpVec2wStartBARPLOT.full) <-
    names(tmpVec2wHatBARPLOT.full)  <-
    names(tmpVec2wRefBARPLOT.full)  <- rownames(inputData)

  is_start <- suffixes == "start"
  is_hat   <- suffixes == "hat"
  is_ref   <- suffixes == "ref"

  tmpVec2wStartBARPLOT.full[is_start] <- wstart[bare_ids[is_start]]
  tmpVec2wHatBARPLOT.full[is_hat]     <- wHat[bare_ids[is_hat]]
  tmpVec2wRefBARPLOT.full[is_ref]     <- wref[bare_ids[is_ref]]

  row_ha <- rowAnnotation(
    foo = anno_empty(border = TRUE),
    wR  = anno_barplot(tmpVec2wRefBARPLOT.full, which = "row",
                       height = 10,
                       gp = gpar(fill = rep("grey80", nrow(inputData)))),
    wH  = anno_barplot(tmpVec2wHatBARPLOT.full, which = "row",
                       height = 10,
                       gp = gpar(fill = rep("grey40", nrow(inputData)))),
    wS  = anno_barplot(tmpVec2wStartBARPLOT.full, which = "row",
                       height = 10,
                       gp = gpar(fill = rep("grey30", nrow(inputData))))
  )

  # ---- D-value column annotation -------------------------------------------
  # Restrict to columns that actually exist in inputData
  finalSelectionOfMetabs <- intersect(
    union(finalSelectionOfMetabs, zoomInMetabs),
    colnames(inputData)
  )

  myDstart <- dstart[finalSelectionOfMetabs]
  myDhat   <- dHat[finalSelectionOfMetabs]
  myDref   <- setNames(as.vector(dref), dimnames(dref)[[1]])[finalSelectionOfMetabs]
  names(myDref) <- finalSelectionOfMetabs

  myDstart_t <- .symlog(myDstart)
  myDhat_t   <- .symlog(myDhat)
  myDref_t   <- .symlog(myDref)

  column_ha_bottom <- columnAnnotation(
    Dstart = myDstart_t,
    Dhat   = myDhat_t,
    Dref   = myDref_t,
    col    = list(Dstart = define_colFun,
                  Dhat   = define_colFun,
                  Dref   = define_colFun),
    show_legend = FALSE
  )

  # ---- row label colors + UPPER CASE ----------------------------------------
  hatString_shrd    <- finalSelectionOfBactCategories[["hatString_shrd"]]
  hatString_spcfc   <- finalSelectionOfBactCategories[["hatString_spcfc"]]
  hatString_xtrs    <- finalSelectionOfBactCategories[["hatString_xtrs"]]
  startString_shrd  <- finalSelectionOfBactCategories[["startString_shrd"]]
  startString_spcfc <- finalSelectionOfBactCategories[["startString_spcfc"]]
  refString_shrd    <- finalSelectionOfBactCategories[["refString_shrd"]]
  refString_spcfc   <- finalSelectionOfBactCategories[["refString_spcfc"]]

  # zoomIn: bacteria in the displayed set → UPPER CASE; others → ignored
  displayed_bare_ids <- .strip_suffix(rownames(inputData))
  overlap_bacts      <- intersect(zoomInBacts, displayed_bare_ids)
  no_overlap_bacts   <- setdiff(zoomInBacts,   displayed_bare_ids)

  if (length(no_overlap_bacts) > 0)
    message("zoomInBacts not in displayed set (ignored): ",
            paste(no_overlap_bacts, collapse = ", "))

  t_mat <- .symlog(inputData)

  labelcolors.row <- rep("black", nrow(t_mat))
  names(labelcolors.row) <- rownames(t_mat)

  if (length(finalSelectionOfBactCategories) > 0) {
    .color_rn <- function(ids, col) {
      valid <- ids[ids %in% names(labelcolors.row)]
      if (length(valid)) labelcolors.row[valid] <<- col
    }
    .color_rn(hatString_shrd,    "darkolivegreen3")
    .color_rn(hatString_spcfc,   "blue")
    .color_rn(hatString_xtrs,    "orange")
    .color_rn(startString_shrd,  "darkgreen")
    .color_rn(startString_spcfc, "navy")
    .color_rn(refString_shrd,    "limegreen")
    .color_rn(refString_spcfc,   "violet")
  }

  upper_idx <- which(displayed_bare_ids %in% overlap_bacts)

  labelfont.row               <- rep("plain", nrow(t_mat))
  labelfont.row[upper_idx]    <- "bold"

  base_row_fs <- if (n_bact <= 30) 14 else if (n_bact <= 60) 10 else 7
  labelfontsize.row           <- rep(base_row_fs, nrow(t_mat))
  labelfontsize.row[upper_idx] <- base_row_fs + 2

  # ---- display row-name substitution ----------------------------------------
  row_bare    <- .strip_suffix(rownames(t_mat))
  row_sfx     <- sub(".*_", "", rownames(t_mat))
  rowlabels   <- paste0(as.vector(newNAMS[row_bare]), "_", row_sfx)
  if (length(upper_idx) > 0)
    rowlabels[upper_idx] <- toupper(rowlabels[upper_idx])

  # ---- column label colors (metabolites) ------------------------------------
  labelcolors.col <- rep("black", ncol(t_mat))
  names(labelcolors.col) <- colnames(t_mat)
  zoom_not_in_sel <- setdiff(zoomInMetabs, finalSelectionOfMetabs)
  if (length(zoom_not_in_sel) > 0) {
    idx_red <- which(names(labelcolors.col) %in% zoom_not_in_sel)
    labelcolors.col[idx_red] <- "red"
  }

  # ---- rename columns -------------------------------------------------------
  newBothLabels <- paste(colnames(t_mat),
                         CHEMnamsKEGGCMPD[colnames(t_mat)],
                         sep = "_")
  colnames(t_mat) <- newBothLabels

  # ---- adaptive font sizes --------------------------------------------------
  base_col_fs <- if (n_metab <= 40) 8 else if (n_metab <= 80) 6 else 5

  # ---- legend ---------------------------------------------------------------
  legend_param <- list(
    legend_direction = "vertical",
    legend_width     = unit(6, "cm"),
    at               = t_breaks,
    labels           = as.character(breaks_vec)
  )

  # ---- derive PDF page size from cell dimensions ----------------------------
  n_col_plot  <- ncol(t_mat)
  n_row_plot  <- nrow(t_mat)

  annot_w_cm  <- 8
  dend_w_cm   <- 6
  legend_w_cm <- 5
  pdf_w_cm    <- n_col_plot * width_per_cell  / 10 + annot_w_cm + dend_w_cm + legend_w_cm
  pdf_h_cm    <- n_row_plot * height_per_cell / 10 + 6
  pdf_w_in    <- pdf_w_cm / 2.54
  pdf_h_in    <- pdf_h_cm / 2.54
  cat(sprintf("PDF dimensions: %.1f x %.1f inches (%.0f x %.0f cm)\n",
              pdf_w_in, pdf_h_in, pdf_w_cm, pdf_h_cm))

  # ---- heatmap 1: clustered -------------------------------------------------
  hmD1 <- Heatmap(
    t_mat,
    name             = "PRMT scores",
    col              = define_colFun,
    width            = unit(n_col_plot * width_per_cell,  "mm"),
    height           = unit(n_row_plot * height_per_cell, "mm"),
    column_title     = paste0(labelText, "_predErr", predErr),
    column_title_gp  = gpar(fontsize = 20, fontface = "bold"),
    cluster_rows     = dend,
    row_split        = nClBact,
    show_row_dend    = TRUE,
    row_dend_side    = "left",
    row_dend_width   = unit(6, "cm"),
    row_dend_reorder = FALSE,
    show_column_dend = TRUE,
    cluster_columns  = dendcpd,
    column_split     = nClCPDS,
    row_gap          = unit(3, "mm"),
    column_gap       = unit(3, "mm"),
    border           = TRUE,
    column_dend_reorder = FALSE,
    row_names_gp     = gpar(fontfamily = "sans",
                             fontsize  = labelfontsize.row,
                             col       = as.vector(labelcolors.row),
                             fontface  = labelfont.row),
    row_labels       = rowlabels,
    column_names_gp  = gpar(fontsize = base_col_fs,
                             col      = as.vector(labelcolors.col)),
    rect_gp          = gpar(col = "black", lw = 0.1),
    na_col           = "grey70",
    show_row_names   = TRUE,
    row_names_side   = "left",
    show_heatmap_legend  = TRUE,
    column_names_rot     = 45,
    left_annotation      = row_ha,
    bottom_annotation    = column_ha_bottom,
    heatmap_legend_param = legend_param
  )

  fileName1 <- paste0(labelText, "_lasagnaPlotSubgroupsClusteredTogether.pdf")
  pdf(fileName1, width = pdf_w_in, height = pdf_h_in)
  plot(hmD1)
  dev.off()
  cat("PDF saved to:", fileName1, "\n")

  # ---- heatmap 2: factor-split ----------------------------------------------
  factorCategories <- factor(
    sub(".*_", "", rownames(t_mat)),
    levels = c("start", "hat", "ref")
  )

  hmD2 <- Heatmap(
    t_mat,
    name             = "PRMT scores",
    col              = define_colFun,
    width            = unit(n_col_plot * width_per_cell,  "mm"),
    height           = unit(n_row_plot * height_per_cell, "mm"),
    column_title     = paste0(labelText, "_predErr", predErr),
    column_title_gp  = gpar(fontsize = 20, fontface = "bold"),
    row_split        = factorCategories,
    show_row_dend    = TRUE,
    row_dend_side    = "left",
    row_dend_width   = unit(6, "cm"),
    row_dend_reorder = FALSE,
    show_column_dend = TRUE,
    cluster_columns  = dendcpd,
    column_split     = nClCPDS,
    row_gap          = unit(3, "mm"),
    column_gap       = unit(3, "mm"),
    border           = TRUE,
    column_dend_reorder = FALSE,
    row_names_gp     = gpar(fontfamily = "sans",
                             fontsize  = labelfontsize.row,
                             col       = as.vector(labelcolors.row),
                             fontface  = labelfont.row),
    row_labels       = rowlabels,
    column_names_gp  = gpar(fontsize = base_col_fs,
                             col      = as.vector(labelcolors.col)),
    rect_gp          = gpar(col = "black", lw = 0.1),
    na_col           = "grey70",
    show_row_names   = TRUE,
    row_names_side   = "left",
    show_heatmap_legend  = TRUE,
    column_names_rot     = 45,
    left_annotation      = row_ha,
    bottom_annotation    = column_ha_bottom,
    heatmap_legend_param = legend_param
  )

  fileName2 <- paste0(labelText, "_lasagnaPlotBactByFactorSubgroup.pdf")
  pdf(fileName2, width = pdf_w_in, height = pdf_h_in)
  plot(hmD2)
  dev.off()
  cat("PDF saved to:", fileName2, "\n")

  return(list(hmD1 = hmD1, hmD2 = hmD2))
}
