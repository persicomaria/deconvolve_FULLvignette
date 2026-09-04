# =============================================================================
# draw_horizontalHM_Fig3A.v6.R
#
# drawLasagna() — four-panel horizontal heatmap for Overleaf / LaTeX
#
# Panel layout (left → right):  wStart | wTraj | wHat | wRef
#
# ------------------------------------------------------------------------
# whichBranch — must match the mode used upstream in customizeInput2LasagnaPlot()
# ------------------------------------------------------------------------
#   "useExactlyProvidedMatrix"  — inputData is the hand-curated Fig 3A matrix
#                                 (customizeInput2LasagnaPlot Mode A).
#   "full"                      — inputData is the full filtered matrix
#                                 (customizeInput2LasagnaPlot Mode B).
#   "sample"                    — inputData is a random sub-sample
#                                 (customizeInput2LasagnaPlot Mode C).
#
#   In branch "useExactlyProvidedMatrix":
#     • finalSelectionOfMetabsSampleOrFull has NO effect (no sampling happens
#       in drawLasagna itself) — pass NULL.
#     • nClCPDS has no effect in drawLasagna() regardless of branch — this
#       function never clusters/splits columns (cluster_columns = FALSE
#       always); the bottom D-value annotation occupies that visual role
#       instead. Pass NULL in every branch to avoid a pointless message.
#     • finalSelectionOfBactCategories may be NULL in principle, but in
#       practice you should simply forward whatever
#       customizeInput2LasagnaPlot(..., useExactlyProvidedMatrix = TRUE)
#       returned — it already derived the categories from deconvoluteRes,
#       restricted to the rows present in your curated matrix.  Row-label
#       COLOR always comes from finalSelectionOfBactCategories, never
#       directly from deconvoluteRes, in every branch.
#     • zoomInMetabs / zoomInBacts correspond respectively to colnames(...)
#       and rownames(...) (bare IDs, no _hat/_start/_ref suffix) of the
#       matrix you provide as inputData.
#     • nClBact may still be set explicitly (e.g. 3) or left NULL for
#       automatic derivation via the sqrt(n/2) rule.
#
# Defensive check (all branches): inputData rownames must end in
# "_hat", "_start", or "_ref". If none do, drawLasagna stops immediately
# with a message suggesting a transpose mistake, instead of silently
# producing empty panels.
#
# Row labels:
#   • Color-coded by bacterial sub-group, from finalSelectionOfBactCategories.
#     All black when that list is empty/NULL.
#   • 4 colors are used here (not 7), because in this 4-panel layout a
#     bacterium's row appears once per panel (wStart|wTraj|wHat|wRef) with
#     identical color in all four — panel identity is already conveyed by
#     column position, so color only needs to encode biological category.
#     (An older single-heatmap layout used 7 colors because each row
#     appeared only once and color had to carry panel identity too.)
#     Color legend (biological category, independent of start/hat/ref panel):
#       olive green  ("darkolivegreen3") — shared with the reference group
#       navy                             — case-specific
#       violet                           — reference-specific
#       orange                           — extras
#       black                            — no category / unmatched
#   • UPPER CASE + bold for bacteria in zoomInBacts.
#   • Suffix (_hat/_start/_ref) is NOT shown in the label text — the color
#     already encodes the category.
#
# Column labels:
#   • RED for metabolites in zoomInMetabs that are ABSENT from the displayed
#     columns (i.e. they were filtered/sampled out upstream).
#   • Default (black) for all others, including zoom metabolites that ARE shown.
#
# Barplot side annotations (left of each panel):
#   wStart panel → wStart weights (steelblue3)
#   wTraj  panel → wTraj = wHat - wStart weights (coral3)
#   wHat   panel → wHat weights (steelblue4)
#   wRef   panel → wRef weights (grey40)
#   These require deconvoluteRes.  When deconvoluteRes = NULL they are
#   silently omitted.
#   Each bar's numeric axis (range of that w vector) is drawn at the TOP of
#   its panel, next to the bold wStart/wTraj/wHat/wRef annotation name —
#   NOT at the bottom. This is deliberate: the bottom of the figure already
#   carries the rotated column names plus the Dstart/Dtraj/Dhat/Dref strip,
#   and placing the bar axis there as well caused the rotated range numbers
#   to visually collide with the "Dstart" annotation. Top placement removes
#   the collision structurally rather than just adding spacing.
#
# Bottom annotation strip: D-values (Dstart, Dtraj, Dhat, Dref).
#   Also requires deconvoluteRes; omitted when NULL.
#
# PDF sizing: derived entirely from width_per_cell / height_per_cell so that
#   \\includegraphics[width=\\textwidth]{file.pdf} in Overleaf always fills the
#   column width correctly.  Recommended starting values for a compact Fig 3A:
#     width_per_cell  = 5   (mm per metabolite column)
#     height_per_cell = 4   (mm per bacteria row)
#
# title — optional figure title spanning all four panels (passed to
# ComplexHeatmap's draw() as column_title, default side = "top", bold 11pt).
# NULL (default) omits the title entirely and uses a smaller top margin;
# any non-NULL string reserves extra top padding (22mm vs the 10mm
# baseline) so the title doesn't collide with the wStart/wTraj/wHat/wRef
# annotation blocks at the top of each panel. wTraj in particular needs
# more clearance than the other three: its xlim is two-sided (wTraj =
# wHat - wStart can be negative or positive), so its rotated axis labels
# print numbers on both ends of the bar and reserve a taller block than
# wStart/wHat/wRef's one-sided 0-to-max xlim. The title font was kept
# small (11pt) specifically so it doesn't itself add to that crowding.
# Useful for distinguishing two aligned samples in side-by-side panels,
# e.g. title = "hea27_pat6 (aligned)".
#
# Source order:
#   source("./src/lasagnaPlot_sources_v6.R")          # helpers + %||%
#   source("./src/customizeInput2LasagnaPlot.v2.R")   # prep function
#   source("./src/draw_horizontalHM_Fig3A.v6.R")      # this file
#
# ------------------------------------------------------------------------
# USAGE EXAMPLES
# ------------------------------------------------------------------------
#
# --- Example 1: Fig 3A panel for Overleaf, curated matrix -----------------
#
# prep_full <- customizeInput2LasagnaPlot(
#   wSmat                              = wSmat_hea27_pat19,
#   deconvoluteRes                     = deconvoluteRes_hea27_pat19,
#   cmpds                              = cmpds_hea27_pat19,
#   zoomInMetabs                       = xmetabs_hea27_pat19,
#   thresh                             = NULL,
#   bactList                           = bacts_hea27_pat19,
#   finalSelectionOfBactSampleOrFull   = "full",
#   finalSelectionOfMetabsSampleOrFull = "full",
#   sample_size                        = NULL,
#   labelText                          = "hea27_pat19",
#   useExactlyProvidedMatrix           = TRUE
# )
#
# res_full <- drawLasagna(
#   inputData                          = prep_full$inputData,
#   whichBranch                        = "useExactlyProvidedMatrix",
#   finalSelectionOfBactCategories     = prep_full$finalSelectionOfBactCategories,
#   finalSelectionOfMetabsSampleOrFull = NULL,   # no effect in this branch
#   zoomInMetabs                       = xmetabs_hea27_pat19,
#   zoomInBacts                        = bacts_hea27_pat19,
#   deconvoluteRes                     = deconvoluteRes_hea27_pat19,
#   nClBact                            = 3,      # or NULL for auto
#   nClCPDS                            = NULL,   # always NULL in this branch
#   labelText                          = "hea27_pat19_fig3A",
#   title                              = "hea27_pat19",  # optional figure title
#   newNAMS                            = newNAMS,
#   CHEMnamsKEGGCMPD                   = CHEMnamsKEGGCMPD,
#   width_per_cell                     = 8,
#   height_per_cell                    = 3,
#   sample_size                        = NULL
# )
#
# --- Example 2: Supplementary figure, full filtered matrix -----------------
#
# prep_supp <- customizeInput2LasagnaPlot(
#   wSmat                              = wSmat_full,
#   deconvoluteRes                     = deconvoluteRes_hea27_pat19,
#   cmpds                              = cmpds_hea27_pat19,
#   zoomInMetabs                       = xmetabs_hea27_pat19,
#   thresh                             = 5,
#   bactList                           = bacts_hea27_pat19,
#   finalSelectionOfBactSampleOrFull   = "full",
#   finalSelectionOfMetabsSampleOrFull = "full",
#   sample_size                        = NULL,
#   labelText                          = "hea27_pat19_supp",
#   useExactlyProvidedMatrix           = FALSE
# )
#
# res_supp <- drawLasagna(
#   inputData                          = prep_supp$inputData,
#   whichBranch                        = "full",
#   finalSelectionOfBactCategories     = prep_supp$finalSelectionOfBactCategories,
#   finalSelectionOfMetabsSampleOrFull = "full",
#   zoomInMetabs                       = xmetabs_hea27_pat19,
#   zoomInBacts                        = bacts_hea27_pat19,
#   deconvoluteRes                     = deconvoluteRes_hea27_pat19,
#   nClBact                            = NULL,
#   nClCPDS                            = NULL,
#   labelText                          = "hea27_pat19_supp_full",
#   newNAMS                            = newNAMS,
#   CHEMnamsKEGGCMPD                   = CHEMnamsKEGGCMPD,
#   width_per_cell                     = 8,
#   height_per_cell                    = 3,
#   sample_size                        = NULL
# )
#
# --- Example 3: Supplementary figure, random sub-sample --------------------
#
# prep_sample <- customizeInput2LasagnaPlot(
#   wSmat                              = wSmat_full,
#   deconvoluteRes                     = deconvoluteRes_hea27_pat19,
#   cmpds                              = cmpds_hea27_pat19,
#   zoomInMetabs                       = xmetabs_hea27_pat19,
#   thresh                             = 5,
#   bactList                           = bacts_hea27_pat19,
#   sample_size                        = 40,
#   labelText                          = "hea27_pat19_sample",
#   useExactlyProvidedMatrix           = FALSE
# )
#
# res_sample <- drawLasagna(
#   inputData                          = prep_sample$inputData,
#   whichBranch                        = "sample",
#   finalSelectionOfBactCategories     = prep_sample$finalSelectionOfBactCategories,
#   finalSelectionOfMetabsSampleOrFull = "sample",
#   zoomInMetabs                       = xmetabs_hea27_pat19,
#   zoomInBacts                        = bacts_hea27_pat19,
#   deconvoluteRes                     = deconvoluteRes_hea27_pat19,
#   nClBact                            = NULL,
#   nClCPDS                            = NULL,
#   labelText                          = "hea27_pat19_sample_draw",
#   newNAMS                            = newNAMS,
#   CHEMnamsKEGGCMPD                   = CHEMnamsKEGGCMPD,
#   width_per_cell                     = 8,
#   height_per_cell                    = 3,
#   sample_size                        = NULL
# )
# =============================================================================
library(Cairo)
drawLasagna <- function(inputData,
                        whichBranch     = c("useExactlyProvidedMatrix", "full", "sample"),
                        finalSelectionOfBactCategories = NULL,
                        finalSelectionOfMetabsSampleOrFull = NULL,
                        zoomInMetabs,
                        zoomInBacts,
                        deconvoluteRes  = NULL,   # NULL is valid for branch "useExactlyProvidedMatrix"
                        nClBact         = NULL,
                        nClCPDS         = NULL,
                        labelText       = " ",
                        title           = NULL,   # figure title spanning all 4 panels; NULL = no title
                        newNAMS,
                        CHEMnamsKEGGCMPD,
                        width_per_cell  = 7,
                        height_per_cell = 6,
                        sample_size     = NULL) {

  whichBranch <- match.arg(whichBranch)

  # ---- finalSelectionOfMetabsSampleOrFull: validated only outside the
  # "useExactlyProvidedMatrix" branch, where it has no effect -----------------
  if (whichBranch == "useExactlyProvidedMatrix") {
    if (!is.null(finalSelectionOfMetabsSampleOrFull))
      message("whichBranch = 'useExactlyProvidedMatrix': ",
              "finalSelectionOfMetabsSampleOrFull is ignored (pass NULL).")
  } else {
    finalSelectionOfMetabsSampleOrFull <- match.arg(
      finalSelectionOfMetabsSampleOrFull %||% "full",
      choices = c("full", "sample")
    )
  }

  # nClCPDS has no effect in drawLasagna() in ANY branch: columns are never
  # clustered/split here (cluster_columns = FALSE always); the bottom
  # D-value annotation strip occupies that visual role instead.
  if (!is.null(nClCPDS))
    message("nClCPDS has no effect in drawLasagna() (columns are never ",
            "clustered here). Pass NULL to silence this message.")
  nClCPDS <- NULL

  library(ComplexHeatmap)
  library(circlize)
  library(grid)
  library(lsa)

  # ---- local helpers (rely on .strip_suffix / .symlog from sources file) ----
  .last_token <- function(x) sub(".*_", "", x)         # "Bact_A_hat" → "hat"
  .strip_sfx  <- function(x) sub("_[^_]+$", "", x)    # "Bact_A_hat" → "Bact_A"

  # ---- dimensions -----------------------------------------------------------
  n_bact  <- nrow(inputData)
  n_metab <- ncol(inputData)

  # ---- defensive check: rownames must carry the _hat/_start/_ref suffix ----
  # If none do, the most likely cause is that inputData was transposed by
  # mistake (rows = metabolites, columns = bacteria) before being passed in.
  # Without this check the function would silently produce three empty
  # start/hat/ref groups and fail much later with a cryptic
  # "subscript out of bounds" error.
  sfx_check <- grepl("_(hat|start|ref)$", rownames(inputData))
  if (!any(sfx_check)) {
    stop("drawLasagna: rownames of inputData don't match the ",
         "`<id>_hat/_start/_ref` pattern \u2014 did you transpose by mistake?\n",
         "  First few rownames seen: ",
         paste(head(rownames(inputData), 5), collapse = ", "))
  }
  if (!all(sfx_check)) {
    bad <- rownames(inputData)[!sfx_check]
    warning("drawLasagna: ", length(bad), " rownames lack the ",
            "_hat/_start/_ref suffix and will be dropped from all panels: ",
            paste(head(bad, 5), collapse = ", "),
            if (length(bad) > 5) ", ..." else "")
  }

  # ---- adaptive font sizes --------------------------------------------------
  # Stepped by matrix size so small (Fig 3A) and large (Supplementary) plots
  # both look good without manual tuning.
  base_row_fs <- if (n_bact  <= 20) 9L
                 else if (n_bact  <= 40) 7L
                 else if (n_bact  <= 80) 5L else 4L
  zoom_row_fs <- min(base_row_fs + 2L, 12L)

  base_col_fs <- if (n_metab <= 20) 8L
                 else if (n_metab <= 40) 6L
                 else if (n_metab <= 80) 5L else 4L

  # ---- cell sizing ----------------------------------------------------------
  cell_h_cm     <- height_per_cell / 10          # mm → cm
  cell_w_cm     <- width_per_cell  / 10
  annot_strip_h <- unit(min(0.8, max(0.3, cell_h_cm * 2)), "cm")
  bar_width_cm  <- max(0.5, min(2.0, cell_h_cm * n_bact * 0.08))

  # ---- cluster-count bookkeeping --------------------------------------------
  # NOTE: neither nClBact nor nClCPDS drives clustering inside drawLasagna()
  # itself — row order comes from the cosine-distance hclust below, and
  # columns are never clustered. Both values are still computed/logged here
  # for parity with drawLasagnaByFactorSubgroups() (which DOES use them) and
  # so suggested_nClBact/suggested_nClCPDS attributes are visible to the user.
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

  # ---- split rows by suffix (start / hat / ref) ----------------------------
  sfx_factor <- factor(.last_token(rownames(inputData)),
                       levels = c("start", "hat", "ref"))
  splitIdx   <- split(seq_len(n_bact), sfx_factor)
  matList    <- lapply(splitIdx, function(i) inputData[i, , drop = FALSE])

  all_bacteria <- unique(c(.strip_sfx(rownames(matList$hat)),
                           .strip_sfx(rownames(matList$start)),
                           .strip_sfx(rownames(matList$ref))))
  cat("Total unique bacteria:", length(all_bacteria), "\n")

  # ---- zero-pad missing bacteria within each panel -------------------------
  # Ensures every panel has the same number of rows even when a bacterium
  # appears in, say, _hat and _start but not _ref.
  .zero_pad <- function(mat, all_ids, suffix) {
    missing <- setdiff(all_ids, .strip_sfx(rownames(mat)))
    if (length(missing) > 0) {
      zm <- matrix(0, nrow = length(missing), ncol = ncol(mat),
                   dimnames = list(paste0(missing, "_", suffix), colnames(mat)))
      mat <- rbind(mat, zm)
    }
    mat
  }
  matList$start      <- .zero_pad(matList$start, all_bacteria, "start")
  matList$hat        <- .zero_pad(matList$hat,   all_bacteria, "hat")
  matList$ref        <- .zero_pad(matList$ref,   all_bacteria, "ref")
  matList$trajectory <- matList$hat - matList$start

  cat("Rows — start:", nrow(matList$start),
      " hat:", nrow(matList$hat),
      " ref:", nrow(matList$ref), "\n")

  # ---- shared row order from cosine clustering on combined matrix -----------
  hc_start    <- .row_clust_cosine(
    cbind(matList$start, matList$trajectory, matList$hat, matList$ref)
  )
  start_order <- hc_start$order

  matList_ord <- list(
    start = matList$start[start_order,      , drop = FALSE],
    traj  = matList$trajectory[start_order, , drop = FALSE],
    hat   = matList$hat[start_order,        , drop = FALSE],
    ref   = matList$ref[start_order,        , drop = FALSE]
  )
  mat_start <- matList_ord$start
  mat_traj  <- matList_ord$traj
  mat_hat   <- matList_ord$hat
  mat_ref   <- matList_ord$ref

  # ---- color function -------------------------------------------------------
  breaks_vec    <- c(-5000, -2000, -1000, -500, -100, -50, -10, -1, -0.1,
                     0, 0.1, 1, 10, 50, 100, 500, 1000, 2000, 5000)
  define_colFun <- .make_colFun(breaks_vec)
  t_breaks      <- .symlog(breaks_vec)

  # ---- column label colors: RED for zoom metabolites absent from display ---
  finalSelectionOfMetabs  <- colnames(mat_start)
  labelcolors.col         <- setNames(rep("black", n_metab), finalSelectionOfMetabs)
  zoom_absent             <- setdiff(zoomInMetabs, finalSelectionOfMetabs)
  if (length(zoom_absent) > 0) {
    labelcolors.col[names(labelcolors.col) %in% zoom_absent] <- "red"
    message("Zoom metabolites absent from display (red labels): ",
            paste(zoom_absent, collapse = ", "))
  }

  # ---- row label colors by sub-group ---------------------------------------
  # Color reflects the BIOLOGICAL category, not which panel (start/hat/ref)
  # the bacterium happens to sit in.
  #
  # NOTE on history: an older, single-heatmap layout used 7 distinct colors
  # (one per start/hat/ref variant of each category) because a bacterium's
  # row appeared only ONCE, so color had to carry both "which category" and
  # "which panel" information at the same time. In THIS 4-panel layout,
  # every bacterium gets FOUR cells — one per panel (wStart | wTraj | wHat |
  # wRef) — and panel identity is already conveyed by column position, not
  # by row color. row_label_colors is computed once and reused identically
  # across all four panels (same row, same color, every time), so encoding
  # the panel in the color again would be redundant. Hence: 4 colors, one
  # per underlying deconvoluteRes vector, not 7.
  #
  # hat_shrd/start_shrd/ref_shrd all derive from the same deconvoluteRes$shrd
  # vector (shared with the reference group), so they share one color.
  # hat_spcfc/start_spcfc both derive from deconvoluteRes$case.spcfc
  # (case-specific) and share a second color. ref_spcfc derives from the
  # separate deconvoluteRes$ref.spcfc vector (reference-specific) and gets
  # its own color.
  subgroup_palette <- c(
    hat_shrd    = "darkolivegreen3",   # shared (with reference)
    start_shrd  = "darkolivegreen3",   # shared (with reference)
    ref_shrd    = "darkolivegreen3",   # shared (with reference)
    hat_spcfc   = "navy",              # case-specific
    start_spcfc = "navy",              # case-specific
    hat_xtrs    = "orange",            # extras
    ref_spcfc   = "violet",            # reference-specific
    none        = "black"
  )

  # subgroup keyed by BARE bacteria ID (no suffix)
  bare_ids_ordered <- .strip_sfx(rownames(mat_start))
  subgroup         <- setNames(rep("none", n_bact), bare_ids_ordered)

  if (length(finalSelectionOfBactCategories) > 0) {
    .assign_sg <- function(sg_name, cat_name) {
      # category IDs carry suffixes (e.g. "Bact_A_hat"); strip before matching
      raw_ids <- finalSelectionOfBactCategories[[cat_name]]
      bare    <- .strip_sfx(raw_ids)
      valid   <- bare[bare %in% names(subgroup)]
      if (length(valid)) subgroup[valid] <<- sg_name
    }
    .assign_sg("hat_shrd",    "hatString_shrd")
    .assign_sg("hat_spcfc",   "hatString_spcfc")
    .assign_sg("hat_xtrs",    "hatString_xtrs")
    .assign_sg("start_shrd",  "startString_shrd")
    .assign_sg("start_spcfc", "startString_spcfc")
    .assign_sg("ref_shrd",    "refString_shrd")
    .assign_sg("ref_spcfc",   "refString_spcfc")
  } else {
    message("finalSelectionOfBactCategories is empty; all row labels colored black.")
  }

  row_label_colors <- subgroup_palette[subgroup]

  # ---- UPPER CASE + bold for zoomInBacts -----------------------------------
  overlap_bacts    <- intersect(zoomInBacts, bare_ids_ordered)
  no_overlap_bacts <- setdiff(zoomInBacts,   bare_ids_ordered)
  if (length(no_overlap_bacts) > 0)
    message("zoomInBacts not in displayed bacteria (ignored): ",
            paste(no_overlap_bacts, collapse = ", "))

  upper_idx <- which(bare_ids_ordered %in% overlap_bacts)

  fs_vec <- rep(base_row_fs, n_bact)
  if (length(upper_idx) > 0) fs_vec[upper_idx] <- zoom_row_fs

  # ---- display row labels: newNAMS[bare_id], no suffix ---------------------
  # The suffix (_start/_hat/_ref) is redundant once row color already encodes
  # the bacterial sub-group category, so it is dropped from the visible label.
  .make_display_labels <- function(mat) {
    bare <- .strip_sfx(rownames(mat))
    lbl  <- as.vector(newNAMS[bare])
    if (length(upper_idx) > 0) lbl[upper_idx] <- toupper(lbl[upper_idx])
    lbl
  }

  # ---- column labels: KEGG code + chemical name ----------------------------
  newBothLabels <- paste(finalSelectionOfMetabs,
                         CHEMnamsKEGGCMPD[finalSelectionOfMetabs],
                         sep = "_")

  # ---- symlog-transform all four panels ------------------------------------
  t_mat_start <- .symlog(mat_start)
  t_mat_traj  <- .symlog(mat_traj)
  t_mat_hat   <- .symlog(mat_hat)
  t_mat_ref   <- .symlog(mat_ref)

  for (m in list(t_mat_start, t_mat_traj, t_mat_hat, t_mat_ref))
    colnames(m) <- newBothLabels
  # assign properly (lapply trick avoids repetition)
  colnames(t_mat_start) <- newBothLabels
  colnames(t_mat_traj)  <- newBothLabels
  colnames(t_mat_hat)   <- newBothLabels
  colnames(t_mat_ref)   <- newBothLabels

  rowlabels_start <- .make_display_labels(mat_start)
  rowlabels_traj  <- .make_display_labels(mat_traj)
  rowlabels_hat   <- .make_display_labels(mat_hat)
  rowlabels_ref   <- .make_display_labels(mat_ref)

  # ---- CSV export -----------------------------------------------------------
  .export_csv <- function(mat, suffix) {
    fname <- paste0("LasagnaPlots2CSVfile_", labelText,
                    "_PRMTscoresFor", suffix, ".csv")
    write.csv(mat, fname, row.names = TRUE)
    cat("Exported", suffix, "PRMT scores to:", fname, "\n")
  }
  .export_csv(t_mat_start, "Start")
  .export_csv(t_mat_traj,  "Traj")
  .export_csv(t_mat_hat,   "Hat")
  .export_csv(t_mat_ref,   "Ref")

  # ==========================================================================
  # Optional components that require deconvoluteRes
  # ==========================================================================
  has_deconv <- !is.null(deconvoluteRes)

  if (has_deconv) {
    result  <- deconvoluteRes
    dstart  <- result$dStart
    dHat    <- result$dHat
    dref    <- result$dRef

    .safe_d <- function(vec, nms, label) {
      out <- vec[nms]
      miss <- nms[is.na(out)]
      if (length(miss)) warning(label, ": D-values missing for ",
                                paste(miss, collapse = ", "), "; set to 0.")
      out[is.na(out)] <- 0
      setNames(out, nms)
    }
    myDstart <- .safe_d(dstart, finalSelectionOfMetabs, "dStart")
    myDhat   <- .safe_d(dHat,   finalSelectionOfMetabs, "dHat")
    myDref   <- .safe_d(setNames(as.vector(dref), dimnames(dref)[[1]]),
                        finalSelectionOfMetabs, "dRef")
    myDtraj  <- myDhat - myDstart

    # ---- alignment guard ---------------------------------------------------
    .chk <- function(a, b, lbl) {
      if (!identical(a, b))
        stop("Name mismatch: matrix cols vs ", lbl,
             "\n  cols:  ", paste(head(a, 4), collapse = ", "),
             "\n  names: ", paste(head(b, 4), collapse = ", "))
    }
    .chk(colnames(mat_start), colnames(mat_hat), "mat_hat")
    .chk(colnames(mat_start), colnames(mat_ref), "mat_ref")
    .chk(colnames(mat_start), names(myDstart),   "myDstart")
    .chk(colnames(mat_start), names(myDhat),     "myDhat")
    .chk(colnames(mat_start), names(myDref),     "myDref")

    myDstart_t <- .symlog(myDstart)
    myDhat_t   <- .symlog(myDhat)
    myDref_t   <- .symlog(myDref)
    myDtraj_t  <- .symlog(myDtraj)

    # ---- bottom D-value annotation strip -----------------------------------
    column_ha_bottom <- columnAnnotation(
      Dstart = anno_simple(myDstart_t, col = define_colFun,
                           which = "column", height = annot_strip_h, border = FALSE),
      Dtraj  = anno_simple(myDtraj_t,  col = define_colFun,
                           which = "column", height = annot_strip_h, border = FALSE),
      Dhat   = anno_simple(myDhat_t,   col = define_colFun,
                           which = "column", height = annot_strip_h, border = FALSE),
      Dref   = anno_simple(myDref_t,   col = define_colFun,
                           which = "column", height = annot_strip_h, border = FALSE),
      annotation_name_side = "left",
      annotation_name_gp   = gpar(fontsize = max(4L, base_col_fs - 1L)),
      show_legend          = TRUE
    )

    # ---- weight vectors for side barplot annotations -----------------------
    ids_s  <- .strip_sfx(rownames(mat_start))
    ids_h  <- .strip_sfx(rownames(mat_hat))
    ids_r  <- .strip_sfx(rownames(mat_ref))

    .w <- function(vec, ids) { out <- vec[ids]; out[is.na(out)] <- 0; out }

    wStart_s  <- .w(result$wStart, ids_s)
    wHat_s    <- .w(result$wHat,   ids_s)
    wTraj_s   <- wHat_s - wStart_s
    wHat_h    <- .w(result$wHat,   ids_h)
    wRef_r    <- .w(result$wRef,   ids_r)

    start_hat_xlim <- c(0, max(c(result$wStart, result$wHat), na.rm = TRUE))
    ref_xlim       <- c(0, max(c(result$wStart, result$wHat, result$wRef),
                                na.rm = TRUE))
    traj_xlim      <- c(min(c(wTraj_s, 0), na.rm = TRUE),
                        max(c(wTraj_s, 0), na.rm = TRUE))

    .single_bar_ha <- function(w_vec, label, xlim, bar_color = "grey40") {
      bar_anno <- anno_barplot(
        w_vec, which = "row",
        gp     = gpar(fill = bar_color, col = NA),
        width  = unit(bar_width_cm, "cm"),
        border = FALSE,
        xlim   = xlim,
        # axis placed at the TOP of each panel (not bottom): the bottom of
        # the figure already carries the column names plus the Dstart/Dtraj/
        # Dhat/Dref annotation strip (bottom_annotation). Putting the rotated
        # numeric range labels there too caused them to visually collide
        # with the "Dstart" annotation row. Top placement keeps this scale
        # entirely clear of that stack, next to the bold wStart/wTraj/wHat/
        # wRef annotation name (also annotation_name_side = "top" below).
        axis_param = list(side = "top", labels_rot = 45,
                          gp   = gpar(fontsize = max(4L, base_col_fs - 2L)))
      )
      do.call(rowAnnotation,
              setNames(list(
                anno_empty(border = FALSE, width = unit(0.5, "mm"), which = "row"),
                bar_anno
              ), c("foo", label)) |>
                c(list(annotation_name_gp   = gpar(fontsize = max(5L, base_row_fs - 2L),
                                                    fontface = "bold"),
                       annotation_name_side = "top",
                       gap                  = unit(0.5, "mm")))
      )
    }

    row_ha_start <- .single_bar_ha(wStart_s, "wStart", start_hat_xlim, "steelblue3")
    row_ha_traj  <- .single_bar_ha(wTraj_s,  "wTraj",  traj_xlim,      "coral3")
    row_ha_hat   <- .single_bar_ha(wHat_h,   "wHat",   start_hat_xlim, "steelblue4")
    row_ha_ref   <- .single_bar_ha(wRef_r,   "wRef",   ref_xlim,       "grey40")

  } else {
    # No deconvoluteRes: omit D-strips and weight barplots
    column_ha_bottom <- NULL
    row_ha_start <- row_ha_traj <- row_ha_hat <- row_ha_ref <- NULL
    message("deconvoluteRes = NULL: D-value strips and weight barplots omitted.")
  }

  # ---- legend ---------------------------------------------------------------
  legend_param <- list(
    title         = "PRMT Score",
    direction     = "vertical",
    legend_width  = unit(1.5, "cm"),
    legend_height = unit(min(4, n_bact * cell_h_cm * 0.4), "cm"),
    at            = t_breaks,
    labels        = as.character(breaks_vec),
    title_gp      = gpar(fontsize = 6L, fontface = "bold"),
    labels_gp     = gpar(fontsize = 5L)
  )

  # ---- shared heatmap builder -----------------------------------------------
  .ht <- function(mat, name, row_labels, row_ha,
                  show_dend = FALSE, show_legend = FALSE) {
    Heatmap(
      mat,
      name             = name,
      col              = define_colFun,
      width            = unit(ncol(mat) * width_per_cell,  "mm"),
      height           = unit(nrow(mat) * height_per_cell, "mm"),
      cluster_rows     = if (show_dend) hc_start else FALSE,
      row_order        = start_order,
      cluster_columns  = FALSE,
      show_row_names   = TRUE,
      row_names_side   = "left",
      row_labels       = row_labels,
      row_names_gp     = gpar(
        fontfamily = "sans",
        fontsize   = fs_vec,
        col        = as.vector(row_label_colors),
        fontface   = ifelse(seq_len(n_bact) %in% upper_idx, "bold", "plain")
      ),
      column_names_gp   = gpar(fontsize = base_col_fs,
                               col      = as.vector(labelcolors.col)),
      column_names_rot  = 45,
      show_column_names = TRUE,
      left_annotation   = row_ha,
      bottom_annotation = column_ha_bottom,
      show_heatmap_legend  = show_legend,
      heatmap_legend_param = if (show_legend) legend_param else NULL,
      show_row_dend        = show_dend,
      row_dend_width       = unit(3, "cm"),
      cell_fun = function(j, i, x, y, w, h, fill) {
        grid.rect(x = x, y = y, width = w, height = h,
                  gp = gpar(col = "grey70", lwd = 0.5))
      }
    )
  }

  ht_start <- .ht(t_mat_start, "start", rowlabels_start, row_ha_start,
                  show_dend = TRUE, show_legend = TRUE)
  ht_traj  <- .ht(t_mat_traj,  "traj",  rowlabels_traj,  row_ha_traj)
  ht_hat   <- .ht(t_mat_hat,   "hat",   rowlabels_hat,   row_ha_hat)
  ht_ref   <- .ht(t_mat_ref,   "ref",   rowlabels_ref,   row_ha_ref)

  ht_list <- ht_start + ht_traj + ht_hat + ht_ref

  # ---- PDF page size -------------------------------------------------------
  # Designed so that \includegraphics[width=\textwidth]{file.pdf} fills the
  # Overleaf column exactly.  For A4 single-column: textwidth ≈ 16 cm.
  bar_total_cm    <- if (has_deconv) (bar_width_cm + 0.5) * 4 else 0
  dend_cm         <- 3.0
  legend_cm       <- 5.0
  annot_legend_cm <- if (has_deconv) 4.0 else 0
  gaps_cm         <- 4 * 0.8    # 4 gaps × 8 mm each
  right_pad_cm    <- 0.5

  pdf_w_cm <- dend_cm +
              4 * (n_metab * cell_w_cm) +
              bar_total_cm +
              gaps_cm +
              legend_cm + annot_legend_cm + right_pad_cm

  d_strip_cm    <- if (has_deconv) 4 * as.numeric(annot_strip_h[[1]]) else 0
  col_name_cm   <- 3.0
  # Extra vertical room for the figure title (column_title), only when one
  # is actually requested -- mirrors top_padding_mm used in the draw() call
  # below (22mm with title vs 10mm baseline without => 12mm = 1.2cm extra),
  # so the PDF page is sized to actually fit the title and the taller
  # wTraj annotation block, rather than relying on padding alone to squeeze
  # it into an already-tight layout.
  title_cm      <- if (!is.null(title)) 1.2 else 0
  pdf_h_cm      <- n_bact * cell_h_cm + d_strip_cm + col_name_cm + title_cm

  pdf_width_in  <- pdf_w_cm  / 2.54
  pdf_height_in <- pdf_h_cm  / 2.54

  cat(sprintf("PDF dimensions: %.1f x %.1f inches (%.1f x %.1f cm)\n",
              pdf_width_in, pdf_height_in, pdf_w_cm, pdf_h_cm))
  cat(sprintf("Overleaf LaTeX: \\includegraphics[width=\\textwidth]{%s}\n",
              paste0(labelText, "_LasagnaPlot_Horizontal.pdf")))

  # ---- write PDF ------------------------------------------------------------
  fileName <- paste0(labelText, "_LasagnaPlot_Horizontal.pdf")
  #pdf(fileName, width = pdf_width_in, height = pdf_height_in)

  # Extra bottom margin only when a title is actually requested, so the
  # title text has clearance below everything already at the bottom
  # (rotated column names + the Dstart/Dtraj/Dhat/Dref annotation strip and
  # its text overlays). The title was moved here from the TOP specifically
  # because the top band has an asymmetric problem: wTraj's bar axis needs
  # more vertical room than wStart/wHat/wRef (its xlim is two-sided, since
  # wTraj = wHat - wStart can be negative or positive, so its rotated axis
  # prints numbers on both ends of the bar), and no amount of extra top
  # padding fully separated the two without also second-guessing wTraj's
  # already-tuned layout. The bottom band has no such asymmetry: the D-strip
  # is ONE shared annotation block spanning all four panels together, not
  # four independent per-panel blocks of different heights, so a title
  # placed below it has a clean, predictable amount of space to clear.
  bottom_padding_mm <- if (!is.null(title)) 14 else 2
  
  draw(ht_list,
       column_title           = title %||% character(0),
       column_title_side      = "bottom",
       column_title_gp        = gpar(fontsize = 11, fontface = "bold"),
       heatmap_legend_side    = "right",
       annotation_legend_side = "right",
       ht_gap  = unit(8, "mm"),
       padding = unit(c(bottom_padding_mm, 2, 10, 2), "mm"))
  # ---- D-value text overlays (only when deconvoluteRes provided) -----------
  if (has_deconv) {
    .decorate_D <- function(annot_name, vals) {
      decorate_annotation(annot_name, {
        grid::grid.text(
          round(vals, 1),
          x   = unit(seq_along(vals) - 0.25, "native"),
          y   = unit(0.5, "npc"),
          rot = 45,
          gp  = grid::gpar(fontsize = max(4L, base_col_fs - 2L))
        )
      })
    }
    .decorate_D("Dstart", myDstart)
    .decorate_D("Dtraj",  myDtraj)
    .decorate_D("Dhat",   myDhat)
    .decorate_D("Dref",   myDref)
  }

  #dev.off()
  #cat("PDF saved to:", fileName, "\n")

  ## Save as PNG (high resolution)
  ## Save as PNG (high resolution with Cairo transparency support)
  Cairo::CairoPNG(
    "/home/maria/deconvolve_github_persicomaria/FULL/clean_codechuncks/figures/hea27_pat6_fig3A_LasagnaPlot_Horizontal.png",
    width  = 4800,  # Drastically widened to fit all 4 panels comfortably
    height = 2400,  # Increased height to keep cells readable
    res    = 300,
    type   = "cairo" # <--- THIS restores your colors!
  )
  bottom_padding_mm <- if (!is.null(title)) 14 else 2
  
  draw(ht_list,
       column_title           = title %||% character(0),
       column_title_side      = "bottom",
       column_title_gp        = gpar(fontsize = 11, fontface = "bold"),
       heatmap_legend_side    = "right",
       annotation_legend_side = "right",
       ht_gap  = unit(8, "mm"),
       padding = unit(c(bottom_padding_mm, 2, 10, 2), "mm"))
  # ---- D-value text overlays (only when deconvoluteRes provided) -----------
  if (has_deconv) {
    .decorate_D <- function(annot_name, vals) {
      decorate_annotation(annot_name, {
        grid::grid.text(
          round(vals, 1),
          x   = unit(seq_along(vals) - 0.25, "native"),
          y   = unit(0.5, "npc"),
          rot = 45,
          gp  = grid::gpar(fontsize = max(4L, base_col_fs - 2L))
        )
      })
    }
    .decorate_D("Dstart", myDstart)
    .decorate_D("Dtraj",  myDtraj)
    .decorate_D("Dhat",   myDhat)
    .decorate_D("Dref",   myDref)
  }
  
  dev.off()
  
  
  invisible(list(
    matrices     = matList_ord,
    clustering   = list(hc_start = hc_start, order = start_order),
    all_bacteria = all_bacteria
  ))
}
