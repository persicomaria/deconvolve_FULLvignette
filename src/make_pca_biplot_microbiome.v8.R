# make_pca_biplot_microbiome.R

make_pca_biplot_microbiome <- function(pr_w,
                                       pcRange              = 1:2,
                                       top_n                = 10,
                                       manual_taxa          = NULL,   # e.g., c("411470") for R. gnavus
                                       bact_name_map        = NULL,   # e.g., newNAMS
                                       show_segments        = FALSE,  # Set FALSE or NULL to hide trajectory lines
                                       show_all_candidates  = TRUE,
                                       global_selected_pairs = NULL,  # e.g. indiStringPairs — the canonical
                                                                      # "heaX_patY" optimal pairs. REQUIRED whenever
                                                                      # pr_w was built from a run that tags more
                                                                      # patients "wref__" than are truly attractors
                                                                      # (e.g. one hea tested against ALL patients).
                                                                      # If NULL, falls back to the old behaviour of
                                                                      # treating every locally wref__-tagged pat as
                                                                      # an attractor (only correct when pr_w already
                                                                      # contains ONLY the globally optimal pairs).
                                       exp_flag             = "wvector_PCA",
                                       save_pdf             = FALSE,
                                       save_png             = TRUE,
                                       png_dpi              = 300,
                                       fig_dir              = "FIGS") {
  
  library(ggplot2)
  library(dplyr)
  library(ggrepel)
  
  # Normalize show_segments if passed as NULL
  show_seg <- if (is.null(show_segments)) FALSE else as.logical(show_segments)
  
  # ── 1. Calculate Variance Explained ───────────────────────────────────────
  var_exp_w <- round(100 * (pr_w$sdev^2 / sum(pr_w$sdev^2)), 1)
  PCX_name  <- paste0("PC", pcRange[1])
  PCY_name  <- paste0("PC", pcRange[2])
  pc1_lab_w <- sprintf("%s (%.1f%%)", PCX_name, var_exp_w[pcRange[1]])
  pc2_lab_w <- sprintf("%s (%.1f%%)", PCY_name, var_exp_w[pcRange[2]])
  
  # ── 2. Extract & Format Scores Matrix ─────────────────────────────────────
  scores_w_raw <- as.data.frame(pr_w$x) %>%
    tibble::rownames_to_column("sample")
  
  # Active experiment samples (wstart / what / wref, however this pr_w run tagged them)
  scores_active_raw_w <- scores_w_raw %>%
    dplyr::filter(grepl("^(wstart|what|wref)__", sample)) %>%
    dplyr::mutate(
      category_raw = sub("__.*", "", sample),
      hea_pat = sub(".*__", "", sample),
      hea     = sub("_pat.*", "", hea_pat),
      pat     = sub(".*_pat", "", hea_pat)
    )
  
  # Determine which pats are TRUE attractors.
  #  - If global_selected_pairs supplied (recommended): a wref__ row only counts as a
  #    real attractor if its hea_pat is in the canonical optimal-pairs list. Any other
  #    wref__-tagged row (e.g. from a hea-vs-all-patients sweep) becomes "candidate".
  #  - If not supplied: fall back to old behaviour — every locally wref__-tagged pat
  #    counts as selected (only correct if pr_w already contains just the optimal pairs).
  scores_active_w <- scores_active_raw_w %>%
    dplyr::mutate(
      category = dplyr::case_when(
        category_raw == "wstart" ~ "wstart",
        category_raw == "what"   ~ "what",
        category_raw == "wref" & is.null(global_selected_pairs)            ~ "wref",
        category_raw == "wref" & hea_pat %in% global_selected_pairs        ~ "wref",
        category_raw == "wref"                                             ~ "candidate"
      ),
      # "what" always keeps the full hea_pat label (e.g. "hea27_pat9"): this
      # identifies the algorithm's predicted/estimated composition when
      # targeting that specific patient — distinct scientific content from
      # the gold "pat9" point (the real patient reference itself). Dropping
      # the hea prefix here would make it impossible to tell the estimate
      # apart from the reference it was aimed at.
      label_clean = dplyr::case_when(
        category == "wstart"                 ~ hea,
        category == "what"                   ~ hea_pat,
        category %in% c("wref", "candidate") ~ paste0("pat", pat)
      )
    )
  
  scores_candidates_from_active_w <- scores_active_w %>%
    dplyr::filter(category == "candidate") %>%
    dplyr::distinct(label_clean, .keep_all = TRUE)
  
  scores_active_w <- scores_active_w %>%
    dplyr::filter(category != "candidate")
  
  selected_pats_w <- scores_active_w %>%
    dplyr::filter(category == "wref") %>%
    dplyr::pull(pat) %>%
    unique()
  
  # Additionally pick up any candidate columns that were NEVER wref__-tagged at all
  # (i.e. genuinely separate, unprefixed candidate columns in pr_w, if present)
  scores_candidates_untagged_w <- scores_w_raw %>%
    dplyr::filter(!grepl("^(wstart|what|wref)__", sample)) %>%
    dplyr::filter(grepl("pat", sample)) %>%
    dplyr::mutate(
      pat = sub(".*_pat", "", sample),
      pat = sub("^pat", "", pat),
      category    = "candidate",
      label_clean = paste0("pat", pat)
    ) %>%
    dplyr::filter(!pat %in% selected_pats_w)
  
  scores_candidates_w <- dplyr::bind_rows(scores_candidates_from_active_w, scores_candidates_untagged_w) %>%
    dplyr::distinct(label_clean, .keep_all = TRUE)
  
  scores_plot_w <- dplyr::bind_rows(scores_candidates_w, scores_active_w)
  
  if (!show_all_candidates) {
    scores_plot_w <- scores_plot_w %>% dplyr::filter(category != "candidate")
  }
  
  cat_levels <- if (show_all_candidates) c("candidate", "wstart", "what", "wref") else c("wstart", "what", "wref")
  scores_plot_w$category <- factor(scores_plot_w$category, levels = cat_levels)
  
  scores_plot_w$PCX_val <- scores_plot_w[[PCX_name]]
  scores_plot_w$PCY_val <- scores_plot_w[[PCY_name]]
  
  # ── 3. Deduplicate Points and Labels for Canvas Display ───────────────────
  scores_display_w <- scores_plot_w %>%
    dplyr::group_by(category, label_clean) %>%
    dplyr::filter(dplyr::row_number() == 1) %>%
    dplyr::ungroup()
  
  # ── 4. Build Segments (If Enabled) ─────────────────────────────────────────
  segments_w_clean <- NULL
  if (show_seg) {
    what_df_w  <- scores_active_w %>% dplyr::filter(category == "what")
    ref_df_w   <- scores_active_w %>% dplyr::filter(category == "wref")
    start_df_w <- scores_active_w %>% dplyr::filter(category == "wstart")
    
    segments_w <- what_df_w %>%
      dplyr::select(sample_what = sample, hea_pat, hea, pat, 
                    PCX_what = dplyr::all_of(PCX_name), PCY_what = dplyr::all_of(PCY_name)) %>%
      dplyr::left_join(
        ref_df_w %>% dplyr::select(sample_ref = sample, hea_pat, 
                                   PCX_ref = dplyr::all_of(PCX_name), PCY_ref = dplyr::all_of(PCY_name)),
        by = "hea_pat"
      )
    
    if ("hea_pat" %in% colnames(start_df_w) && any(start_df_w$hea_pat %in% segments_w$hea_pat)) {
      segments_w <- segments_w %>%
        dplyr::left_join(
          start_df_w %>% dplyr::select(hea_pat, 
                                       PCX_start = dplyr::all_of(PCX_name), PCY_start = dplyr::all_of(PCY_name)),
          by = "hea_pat"
        )
    } else {
      segments_w <- segments_w %>%
        dplyr::left_join(
          start_df_w %>% dplyr::select(hea, 
                                       PCX_start = dplyr::all_of(PCX_name), PCY_start = dplyr::all_of(PCY_name)),
          by = "hea"
        )
    }
    
    segments_w_clean <- segments_w %>%
      dplyr::filter(!is.na(PCX_start) & !is.na(PCX_what) & !is.na(PCX_ref))
  }
  
  # ── 5. Loadings & Taxa Name Lookup (FIXED SCALING LAYER) ──────────────────
  loadings_all <- as.data.frame(pr_w$rotation) %>%
    tibble::rownames_to_column("species_raw")
  
  loadings_all$PCX_rot <- loadings_all[[PCX_name]]
  loadings_all$PCY_rot <- loadings_all[[PCY_name]]
  
  loadings_all <- loadings_all %>%
    dplyr::mutate(magnitude = sqrt(PCX_rot^2 + PCY_rot^2)) %>%
    dplyr::arrange(desc(magnitude))
  
  # Get top N taxa by magnitude
  top_by_mag <- head(loadings_all, top_n)
  
  # Combine with manual taxa (e.g. R. gnavus "411470")
  if (!is.null(manual_taxa)) {
    manual_df  <- loadings_all %>% dplyr::filter(species_raw %in% manual_taxa)
    loadings_w <- dplyr::bind_rows(top_by_mag, manual_df) %>% 
      dplyr::distinct(species_raw, .keep_all = TRUE)
  } else {
    loadings_w <- top_by_mag
  }
  
  # Map species TaxIDs to names
  if (!is.null(bact_name_map)) {
    looked_up <- bact_name_map[loadings_w$species_raw]
    fallback_mask <- is.na(looked_up) | looked_up == ""
    looked_up[fallback_mask] <- loadings_w$species_raw[fallback_mask]
    loadings_w$species_label <- as.character(looked_up)
  } else {
    loadings_w$species_label <- loadings_w$species_raw
  }
  
  # CREATE PCX_scaled & PCY_scaled FOR THE FINAL DISPLAY DATA FRAME
  max_score_range <- max(abs(c(scores_display_w$PCX_val, scores_display_w$PCY_val)), na.rm = TRUE)
  arrow_scale_factor <- (max_score_range / max(loadings_w$magnitude, na.rm = TRUE)) * 0.85
  
  loadings_w <- loadings_w %>%
    dplyr::mutate(
      PCX_scaled = PCX_rot * arrow_scale_factor,
      PCY_scaled = PCY_rot * arrow_scale_factor
    )
  
  # ── 6. Aesthetics Palette ──────────────────────────────────────────────────
  # Colour rules (per PI):
  #   - "start"   -> dark green / olive green
  #   - "hat"     -> blue
  #   - "patient" (wref + candidate) -> gold, distinguished from each other by SIZE
  #       wref      = selected attractor patient  -> larger, richer gold
  #       candidate = non-attractor patient        -> smaller, paler gold
  W_CATEGORY_COLOURS <- c(
    candidate = "gold1",            # Non-attractor patients — pale gold, smaller point
    wstart    = "darkgreen",        # Initial healthy state — dark green
    what      = "blue3",            # Predicted ("hat") composition — blue
    wref      = "gold4"             # Selected attractor patients — rich gold, larger point
  )
  W_CATEGORY_SHAPES  <- c(candidate = 4, wstart = 16, what = 17, wref = 15)
  W_CATEGORY_SIZES   <- c(candidate = 2.5, wstart = 3.0, what = 3.5, wref = 6.5)
  W_CATEGORY_LABELS  <- c(
    candidate = "Non-Attractor Patient (Unselected)",
    wstart    = "Initial State (w_start)",
    what      = "Predicted Landing (w_hat)",
    wref      = "Selected Attractor Patient (w_ref)"
  )
  
  # ── 7. Assemble Plot ───────────────────────────────────────────────────────
  p <- ggplot()
  
  # Trajectory Segments
  if (show_seg && !is.null(segments_w_clean) && nrow(segments_w_clean) > 0) {
    p <- p +
      geom_segment(
        data     = segments_w_clean,
        aes(x = PCX_start, y = PCY_start, xend = PCX_what, yend = PCY_what),
        linetype = "dashed", colour = "navy", linewidth = 0.5, alpha = 0.6, na.rm = TRUE
      ) +
      geom_segment(
        data     = segments_w_clean,
        aes(x = PCX_what, y = PCY_what, xend = PCX_ref, yend = PCY_ref),
        linetype = "dashed", colour = "firebrick", linewidth = 0.5, alpha = 0.6, na.rm = TRUE
      )
  }
  
  # Taxa Loading Arrows & Labels
  if (nrow(loadings_w) > 0) {
    p <- p +
      geom_segment(
        data     = loadings_w,
        aes(x = 0, y = 0, xend = PCX_scaled, yend = PCY_scaled),
        arrow    = arrow(length = unit(0.2, "cm")),
        color    = "pink3", linewidth = 0.6, alpha = 0.8
      ) +
      geom_text_repel(
        data          = loadings_w,
        aes(x = PCX_scaled, y = PCY_scaled, label = species_label),
        color         = "pink3",
        fontface      = "bold",
        size          = 4.5,
        segment.color = "grey70",
        max.overlaps  = Inf,
        seed          = 123
      )
  }
  
  # Scores & Points Layer
  p <- p +
    geom_point(
      data = scores_display_w,
      aes(x = PCX_val, y = PCY_val, colour = category, shape = category, size = category),
      alpha = 0.85
    ) +
    geom_text_repel(
      data = scores_display_w,
      aes(x = PCX_val, y = PCY_val, label = label_clean, colour = category),
      size          = 5,
      fontface      = "bold",
      max.overlaps  = 30,
      box.padding   = 0.4,
      point.padding = 0.3,
      segment.color = "grey60",
      seed          = 123
    ) +
    scale_colour_manual(name = "Microbiome Position", values = W_CATEGORY_COLOURS, labels = W_CATEGORY_LABELS) +
    scale_shape_manual(name  = "Microbiome Position", values = W_CATEGORY_SHAPES,  labels = W_CATEGORY_LABELS) +
    scale_size_manual(name   = "Microbiome Position", values = W_CATEGORY_SIZES,   labels = W_CATEGORY_LABELS) +
    coord_fixed(ratio = 1, clip = "off") +
    theme_bw(base_size = 18) +
    theme(
      panel.grid.minor = element_blank(),
      legend.title     = element_text(face = "bold"),
      legend.text      = element_text(size = 13),
      legend.position  = "bottom",
      plot.title       = element_text(face = "bold", hjust = 0.5)
    ) +
    labs(
      title = paste0("PCA Space: Microbiome Vectors (", exp_flag, ")"),
      x     = pc1_lab_w,
      y     = pc2_lab_w
    )
  
  # ── 8. Export Files ────────────────────────────────────────────────────────
  if (!dir.exists(fig_dir)) dir.create(fig_dir, recursive = TRUE)
  base_fn <- file.path(fig_dir, paste0("pca_biplot_microbiome_", exp_flag))
  
  if (save_pdf) {
    ggsave(paste0(base_fn, ".pdf"), plot = p, width = 16, height = 12, units = "in", device = "pdf")
  }
  if (save_png) {
    ggsave(paste0(base_fn, ".png"), plot = p, width = 16, height = 12, units = "in", dpi = png_dpi, device = "png")
  }
  
  invisible(list(prcomp = pr_w, scores = scores_display_w, loadings = loadings_w, plot = p))
}
