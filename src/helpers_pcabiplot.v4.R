# =============================================================================
# helpers_pcabiplot.R
# Three helper functions used by make_pca_biplot():
#   1. build_scores_df    — extracts PCA scores + parses category/label/patient
#   2. build_loadings_df  — extracts scaled loadings + selected flag
#   3. select_loadings    — returns named logical vector of which loadings to show
#                           supports: magnitude | contrib | quality |
#                                     quadrant_top_n | sector_top_n
# =============================================================================

# ── 1. build_scores_df ────────────────────────────────────────────────────────
build_scores_df <- function(pr, pcRange) {
  PCX <- paste0("PC", pcRange[1])
  PCY <- paste0("PC", pcRange[2])

  as.data.frame(pr$x) %>%
    tibble::rownames_to_column("sample_id") %>%
    dplyr::mutate(
      category = sub("__.*",     "", sample_id),   # "wref__hea27_pat6" → "wref"
      label    = sub("^[^_]+__", "", sample_id),   # "wref__hea27_pat6" → "hea27_pat6"
      patient  = sub("^hea[0-9]+_", "", label),    # "hea27_pat6"       → "pat6"
      PCX_val  = .data[[PCX]],
      PCY_val  = .data[[PCY]]
    )
}

# ── 2. build_loadings_df ──────────────────────────────────────────────────────
build_loadings_df <- function(pr, pcRange, arrow_scale, selected_flags) {
  PCX <- paste0("PC", pcRange[1])
  PCY <- paste0("PC", pcRange[2])

  as.data.frame(pr$rotation) %>%
    tibble::rownames_to_column("feature") %>%
    dplyr::mutate(
      selected = selected_flags[feature],
      PCX_val  = .data[[PCX]] * arrow_scale,
      PCY_val  = .data[[PCY]] * arrow_scale
    )
}

# ── 3. select_loadings ────────────────────────────────────────────────────────
# criterion options:
#   magnitude      — global top_n by absolute loading magnitude
#   contrib        — global top_n by contribution to selected PCs
#   quality        — global top_n by cos2 quality
#   quadrant_top_n — top_n per PCA quadrant (Q1–Q4), Katka mode
#   sector_top_n   — top_n per 30° angular sector (12 sectors), boss request 3

select_loadings <- function(pr,
                            pcRange,
                            mode      = "top_n",
                            top_n     = 3,
                            criterion = "magnitude",
                            manual    = NULL) {

  rot      <- pr$rotation
  pc_names <- paste0("PC", pcRange)

  # ── mode: all ────────────────────────────────────────────────────────────────
  if (mode == "all") {
    return(setNames(rep(TRUE, nrow(rot)), rownames(rot)))
  }

  # ── mode: manual ─────────────────────────────────────────────────────────────
  if (mode == "manual") {
    if (is.null(manual))
      stop("select_loadings: mode = 'manual' requires a non-NULL manual vector.")
    return(setNames(rownames(rot) %in% manual, rownames(rot)))
  }

  # ── shared pre-computation for all top_n criteria ────────────────────────────
  eig              <- pr$sdev^2
  squared_loadings <- rot^2
  abs_loadings     <- abs(rot)
  contrib          <- sweep(squared_loadings, 2, colSums(squared_loadings), "/")
  cos2             <- sweep(squared_loadings, 2, eig, "*")

  # ── classic criteria: magnitude | contrib | quality ──────────────────────────
  if (!criterion %in% c("quadrant_top_n", "sector_top_n")) {
    crit_mat <- switch(criterion,
      magnitude = abs_loadings,
      contrib   = contrib,
      quality   = cos2,
      stop(sprintf(
        "select_loadings: unknown criterion '%s'. Must be: magnitude | contrib | quality | quadrant_top_n | sector_top_n.",
        criterion))
    )
    crit_vals <- rowSums(crit_mat[, pc_names, drop = FALSE])
    top_vars  <- names(sort(crit_vals, decreasing = TRUE))[1:min(top_n, nrow(rot))]
    message(sprintf("Top %d loadings (%s): %s",
                    length(top_vars), criterion,
                    paste(top_vars, collapse = ", ")))
    return(setNames(rownames(rot) %in% top_vars, rownames(rot)))
  }

  # ── shared data frame for spatial criteria ───────────────────────────────────
  ldg <- as.data.frame(rot)
  ldg$var     <- rownames(ldg)
  ldg$PC1_use <- ldg[[pc_names[1]]]
  ldg$PC2_use <- ldg[[pc_names[2]]]
  ldg$magnitude <- sqrt(ldg$PC1_use^2 + ldg$PC2_use^2)

  # ── KATKA MODE: quadrant_top_n ───────────────────────────────────────────────
  # top_n loadings per quadrant (Q1–Q4), 4 × top_n total
  if (criterion == "quadrant_top_n") {
    ldg <- ldg %>%
      dplyr::mutate(
        quadrant = dplyr::case_when(
          PC1_use >= 0 & PC2_use >= 0 ~ "Q1",
          PC1_use <  0 & PC2_use >= 0 ~ "Q2",
          PC1_use <  0 & PC2_use <  0 ~ "Q3",
          PC1_use >= 0 & PC2_use <  0 ~ "Q4"
        )
      ) %>%
      dplyr::group_by(quadrant) %>%
      dplyr::arrange(dplyr::desc(magnitude)) %>%
      dplyr::slice_head(n = top_n) %>%
      dplyr::ungroup()

    top_vars <- ldg$var
    message(sprintf("Top %d loadings per quadrant (Katka mode): %s",
                    top_n, paste(top_vars, collapse = ", ")))
    return(setNames(rownames(rot) %in% top_vars, rownames(rot)))
  }

  # ── BOSS MODE: sector_top_n ──────────────────────────────────────────────────
  # Each quadrant split into 3 sectors of 30° → 12 sectors × top_n total.
  # atan2 gives angle in (-180°, 180°]; %% 360 maps to [0°, 360°).
  # ceiling(angle / 30) gives sector index 1..12 (angle=0 → ceiling=0, fix to 12).
  if (criterion == "sector_top_n") {
    ldg <- ldg %>%
      dplyr::mutate(
        angle_deg = (atan2(PC2_use, PC1_use) * 180 / pi) %% 360,
        sector    = paste0("S", ifelse(angle_deg == 0, 12,
                                       ceiling(angle_deg / 30)))
      ) %>%
      dplyr::group_by(sector) %>%
      dplyr::arrange(dplyr::desc(magnitude)) %>%
      dplyr::slice_head(n = top_n) %>%
      dplyr::ungroup()

    top_vars <- ldg$var
    message(sprintf("Top %d loadings per 30° sector (12 sectors): %s",
                    top_n, paste(top_vars, collapse = ", ")))
    return(setNames(rownames(rot) %in% top_vars, rownames(rot)))
  }

}   # end select_loadings
