# make_pca_biplot_metabolome.R

make_pca_biplot <- function(pr,
                            scores_input         = NULL,
                            pcRange              = 1:2,
                            arrow_scale          = 18,
                            loading_scale_factor = 3.0,
                            show_loadings        = TRUE,
                            loading_mode         = "top_n",
                            top_n                = 10,
                            criterion            = "magnitude",
                            manual               = NULL,
                            chem_name_map        = NULL,
                            show_segments        = FALSE,
                            show_all_candidates  = TRUE,
                            exp_flag             = "dvectors",
                            save_pdf             = FALSE,
                            save_png             = TRUE,
                            png_dpi              = 300,
                            fig_dir              = "FIGS",
                            dataset_id           = NULL,
                            pred_error           = NULL) {
  
  # ── Aesthetics & Palette ──────────────────────────────────────────────────
  # Colour rules (per PI):
  #   - "start"   -> dark green / olive green
  #   - "hat"     -> blue
  #   - "patient" (wref + candidate) -> gold, distinguished from each other by SIZE
  #       wref      = selected attractor patient  -> larger, richer gold
  #       candidate = non-attractor patient        -> smaller, paler gold
  CATEGORY_COLOURS <- c(
    candidate = "gold1",            # Non-attractor patients — pale gold, smaller point
    wstart    = "#C76E00",  # Initial healthy state — olive/dark green
    what      = "blue3",            # Predicted ("hat") composition — blue
    wref      = "gold4"             # Selected attractor patients — rich gold, larger point
  )
  
  CATEGORY_SHAPES <- c(
    candidate = 4,            # Cross (X) for background candidates
    wstart    = 16,           # Solid Circle
    what      = 17,           # Solid Triangle
    wref      = 15            # Solid Square
  )
  
  CATEGORY_SIZES <- c(
    candidate = 2.5,          # Subdued size
    wstart    = 3.0,
    what      = 3.5,
    wref      = 6.5           # Prominent attractor size
  )
  
  CATEGORY_LABELS <- c(
    candidate = "Non-Attractor Patient (Unselected)",
    wstart    = "Initial State (d_start)",
    what      = "Predicted Landing (d_hat)",
    wref      = "Selected Attractor Patient (d_ref)"
  )
  
  PCX_name <- paste0("PC", pcRange[1])
  PCY_name <- paste0("PC", pcRange[2])
  var_exp  <- (pr$sdev^2 / sum(pr$sdev^2)) * 100
  
  PCX_label <- sprintf("%s (%.1f%%)", PCX_name, var_exp[pcRange[1]])
  PCY_label <- sprintf("%s (%.1f%%)", PCY_name, var_exp[pcRange[2]])
  
  # ── Scores Preparation ────────────────────────────────────────────────────
  scores_df <- scores_input
  
  # Filter out background candidates if user turns feature off
  if (!show_all_candidates) {
    scores_df <- scores_df %>% dplyr::filter(category != "candidate")
  }
  
  # Set category factor levels for legend order and drawing hierarchy
  cat_levels <- if (show_all_candidates) c("candidate", "wstart", "what", "wref") else c("wstart", "what", "wref")
  scores_df$category <- factor(scores_df$category, levels = cat_levels)
  
  # Assign PC coordinate column names
  scores_df$PCX_val <- scores_df[[PCX_name]]
  scores_df$PCY_val <- scores_df[[PCY_name]]
  
  # ── Deduplicate Text Canvas Layer ─────────────────────────────────────────
  text_df <- scores_df %>%
    dplyr::group_by(category, label_clean) %>%
    dplyr::filter(dplyr::row_number() == 1) %>%
    dplyr::ungroup()
  
  # ── Loadings Setup ────────────────────────────────────────────────────────
  fg_ldg <- NULL
  if (show_loadings) {
    sel_flags   <- select_loadings(pr, pcRange, loading_mode, top_n, criterion, manual)
    loadings_df <- build_loadings_df(pr, pcRange, arrow_scale, sel_flags)
    
    loadings_df$PCX_scaled <- loadings_df$PCX_val * loading_scale_factor
    loadings_df$PCY_scaled <- loadings_df$PCY_val * loading_scale_factor
    fg_ldg <- subset(loadings_df, selected)
    
    if (nrow(fg_ldg) > 0) {
      fg_ldg$x_lab <- fg_ldg$PCX_scaled * 1.08
      fg_ldg$y_lab <- fg_ldg$PCY_scaled * 1.08
      
      if (!is.null(chem_name_map)) {
        looked_up                <- chem_name_map[fg_ldg$feature]
        fallback_mask            <- is.na(looked_up)
        looked_up[fallback_mask] <- fg_ldg$feature[fallback_mask]
        fg_ldg$chem_label        <- as.character(looked_up)
      } else {
        fg_ldg$chem_label <- fg_ldg$feature
      }
    }
  }
  
  # ── Base Plot Construction ──────────────────────────────────────────────────
  p <- ggplot()
  
  # ── 1. Points & Repelled Labels ─────────────────────────────────────────────
  p <- p +
    geom_point(
      data = scores_df,
      aes(
        x      = PCX_val,
        y      = PCY_val,
        colour = category,
        shape  = category,
        size   = category
      ),
      alpha = 0.85
    ) +
    geom_text_repel(
      data = text_df,
      aes(x = PCX_val, y = PCY_val, label = label_clean, colour = category),
      size          = 5,
      fontface      = "bold",
      max.overlaps  = 35,
      box.padding   = 0.4,
      point.padding = 0.3,
      segment.color = "grey60",
      seed          = 123
    )
  
  # ── 2. Foreground Loadings ──────────────────────────────────────────────────
  if (show_loadings && !is.null(fg_ldg) && nrow(fg_ldg) > 0) {
    p <- p +
      geom_segment(
        data = fg_ldg,
        aes(x = 0.001, y = 0.001, xend = PCX_scaled, yend = PCY_scaled),
        colour = "#8B1A1A", linewidth = 0.6, arrow = arrow(length = unit(0.25, "cm"))
      ) +
      geom_text_repel(
        data = fg_ldg,
        aes(x = x_lab, y = y_lab, label = chem_label),
        size = 4.5, fontface = "bold", colour = "#8B1A1A", segment.color = NA,
        max.overlaps = Inf, seed = 1
      )
  }
  
  # ── 3. Scales & Styling ─────────────────────────────────────────────────────
  p <- p +
    scale_x_continuous(expand = expansion(mult = 0.15)) +
    scale_y_continuous(expand = expansion(mult = 0.15)) +
    scale_colour_manual(name = "Metabolome Position", values = CATEGORY_COLOURS, labels = CATEGORY_LABELS) +
    scale_shape_manual(name  = "Metabolome Position", values = CATEGORY_SHAPES,  labels = CATEGORY_LABELS) +
    scale_size_manual(name   = "Metabolome Position", values = CATEGORY_SIZES,   labels = CATEGORY_LABELS) +
    coord_fixed(ratio = 1, clip = "off") +
    theme_bw(base_size = 18) +
    theme(
      panel.grid.minor = element_blank(),
      legend.title     = element_text(face = "bold"),
      legend.text      = element_text(size = 13),
      legend.position  = "bottom"
    ) +
    labs(
      title = paste0("PCA Space: Selected Attractors vs. Full Candidate Space (", exp_flag, ")"),
      x     = PCX_label,
      y     = PCY_label
    )
  
  # ── 4. File Exports ─────────────────────────────────────────────────────────
  if (!dir.exists(fig_dir)) dir.create(fig_dir, recursive = TRUE)
  base_fn <- file.path(fig_dir, paste0("pca_biplot_", exp_flag))
  
  if (save_pdf) {
    ggsave(paste0(base_fn, ".pdf"), plot = p, width = 18, height = 16, units = "in", device = "pdf")
  }
  if (save_png) {
    ggsave(paste0(base_fn, ".png"), plot = p, width = 18, height = 16, units = "in", dpi = png_dpi, device = "png")
  }
  
  invisible(list(prcomp = pr, scores = scores_df, plot = p))
}
