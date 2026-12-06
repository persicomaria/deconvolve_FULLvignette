# =============================================================================
# plot_reconstruction_pca.R
# =============================================================================
# Draw a PCA biplot of starting, reconstructed and reference community profiles.
# The same function draws microbial-composition and metabolic-potential plots.
#
# PCA fitting and data transformations take place in the analysis script.
# This function only draws an existing PCA; it returns a ggplot object.
# Save the returned plot with ggsave(..., device = "png").
#
# Required packages (load in the calling script): ggplot2, ggrepel.
#
# INPUTS
#   pr              A prcomp object. Row names of pr$x identify the profiles.
#   sample_info     Data frame with one row per displayed profile:
#                     id       matches a row name of pr$x;
#                     category is candidate, start, hat or ref;
#                     label    is the displayed text.
#   triplets        Data frame with start, hat and ref columns containing profile
#                   IDs from sample_info$id. Used for connections and highlighting.
#                   References can be shared by several triplets without being
#                   duplicated in the PCA input matrix.
#
# OPTIONS
#   profile_type       "microbiome" or "metabolic"; controls legend text and
#                      loading-arrow colour. Point colours are shared.
#   feature_labels     Optional named vector: feature ID -> readable label.
#                      Missing/empty labels fall back to feature IDs.
#   loading_selection  "magnitude": top_n by loading-vector length in the chosen
#                      PC plane; "sector": top_n per angular sector of sector_width degrees.
#   sector_width       Sector width in degrees (default 30); e.g. 15 gives
#                      24 sectors. Only used for loading_selection = "sector".
#   top_n              Number selected globally or per sector, respectively.
#   manual_features    Optional feature IDs added to the selected loading arrows.
#                      Only features present in pr$rotation can be displayed.
#   loading_scale      Multiplier for arrow coordinates. NULL scales the longest
#                      loading vector to 85% of the largest absolute score.
#                      This is a display adjustment, not a change to PCA scores.
#   show_segments      Draw start -> hat -> ref links for the supplied triplets.
#   highlight_reference Reference ID (e.g. "ref:pat6" or "pat6") to highlight.
#                      NULL keeps all original colours. Other profiles and their
#                      labels become background_colour; shapes/sizes stay unchanged.
#                      Connections are restricted to the highlighted triplets.
#   background_colour  Colour of profiles outside the highlighted triplets.
#   loadings_above_background TRUE draws grey profiles first, then loadings,
#                      then connections and highlighted profiles. FALSE retains
#                      the original layering with loadings beneath all profiles.
#   pc                 The two principal components to display, e.g. c(1, 2).
#   title              Optional plot title.
#
# EXAMPLE
#   source("plot_reconstruction_pca.R")
#   p <- plot_reconstruction_pca(
#     pr_w, cohort_info, cohort_triplets,
#     profile_type = "microbiome", feature_labels = taxon_label_map
#   )
#   ggsave("Figure10_microbiome_PCA.png", p,
#          width = 16, height = 16, units = "in", dpi = 300, device = "png")
# =============================================================================

plot_reconstruction_pca <- function(
    pr,
    sample_info,
    triplets,
    profile_type = "microbiome",
    feature_labels = NULL,
    loading_selection = "magnitude",
    top_n = 10,
    manual_features = NULL,
    loading_scale = NULL,
    show_segments = FALSE,
    pc = c(1, 2),
    title = NULL,
    sector_width = 30,
    highlight_reference = NULL,
    background_colour = "grey80",
    loadings_above_background = FALSE
) {
  # 1. Profile coordinates and drawing order ----------------------------------
  scores <- sample_info
  scores$x <- pr$x[scores$id, pc[1]]
  scores$y <- pr$x[scores$id, pc[2]]
  scores$category <- factor(
    scores$category,
    levels = c("candidate", "start", "hat", "ref")
  )
  drawing_order <- c("candidate", "start", "ref", "hat")
  scores <- scores[order(match(scores$category, drawing_order)), ]

  # Highlight triplets sharing the selected reference, without refitting PCA.
  highlighted_triplets <- triplets
  scores$highlighted <- TRUE

  if (!is.null(highlight_reference)) {
    reference_ids <- unique(as.character(triplets$ref))
    selected_reference <- reference_ids[
      reference_ids == highlight_reference |
        sub("^ref:", "", reference_ids) == highlight_reference
    ]
    if (length(selected_reference) != 1L) {
      stop("highlight_reference must identify one reference in triplets$ref.")
    }

    highlighted_triplets <- triplets[
      triplets$ref == selected_reference, , drop = FALSE
    ]
    highlighted_ids <- unique(c(
      as.character(highlighted_triplets$start),
      as.character(highlighted_triplets$hat),
      as.character(highlighted_triplets$ref)
    ))
    scores$highlighted <- scores$id %in% highlighted_ids
    # Background first; highlighted triangles remain above reference squares.
    scores <- scores[order(scores$highlighted), ]
  }

  scores$display_colour <- ifelse(
    scores$highlighted, as.character(scores$category), "background"
  )

  # 2. Select loading arrows --------------------------------------------------
  loadings <- data.frame(
    feature = rownames(pr$rotation),
    x = pr$rotation[, pc[1]],
    y = pr$rotation[, pc[2]]
  )
  loadings$magnitude <- sqrt(loadings$x^2 + loadings$y^2)

  if (loading_selection == "magnitude") {
    selected <- head(order(-loadings$magnitude), top_n)
  } else {
    # Keep the original boundary convention: (0, width], (width, 2 * width], ...
    # Angle zero belongs to the last sector, matching the original 30-degree code.
    angle <- (atan2(loadings$y, loadings$x) * 180 / pi) %% 360
    sector <- ifelse(angle == 0, ceiling(360 / sector_width),
                     ceiling(angle / sector_width))
    selected <- integer()

    for (s in unique(sector)) {
      ii <- which(sector == s)
      selected <- c(
        selected,
        head(ii[order(-loadings$magnitude[ii])], top_n)
      )
    }
  }

  selected <- unique(c(
    selected,
    which(loadings$feature %in% manual_features)
  ))
  loadings <- loadings[selected, ]

  # 3. Scale and label the selected loading arrows -----------------------------
  if (is.null(loading_scale)) {
    loading_scale <- 0.85 * max(abs(c(scores$x, scores$y))) /
      max(loadings$magnitude)
  }

  loadings$x <- loadings$x * loading_scale
  loadings$y <- loadings$y * loading_scale
  loadings$label <- loadings$feature

  if (!is.null(feature_labels)) {
    labels <- as.character(feature_labels[loadings$feature])
    ii <- !is.na(labels) & nzchar(labels)
    loadings$label[ii] <- labels[ii]
  }

  # 4. Colours, symbols and legend text ---------------------------------------
  colours <- c(
    candidate = "gold2",
    start = "darkgreen",
    hat = "blue3",
    ref = "#C76E00"
  )
  shapes <- c(candidate = 15, start = 16, hat = 17, ref = 15)
  sizes <- c(candidate = 3, start = 3, hat = 3.5, ref = 6.5)

prefix <- if (profile_type == "microbiome") "w" else "d"

category_labels <- setNames(
  parse(text = c(
    candidate = '"Other CRC reference"',
    start = sprintf('"Initial state ("*%s[start]*")"', prefix),
    hat = sprintf('"Reconstructed profile ("*hat(%s)*")"', prefix),
    ref = sprintf('"Attractor (best-performing reference) ("*%s[ref]*")"', prefix)
  )),
  c("candidate", "start", "hat", "ref")
)

    legend_title <- if (profile_type == "microbiome") {
  ""
} else {
  ""
}
  arrow_colour <- if (profile_type == "microbiome") "pink3" else "#8B1A1A"

  # 5. Optional triplet connections -------------------------------------------
  connection_layers <- list()

  if (show_segments) {
    segments <- data.frame()

    for (i in seq_len(nrow(highlighted_triplets))) {
      profile_ids <- c(
        highlighted_triplets$start[i],
        highlighted_triplets$hat[i],
        highlighted_triplets$ref[i]
      )
      z <- scores[match(profile_ids, scores$id), ]
      segments <- rbind(
        segments,
        data.frame(
          x = z$x[1:2],
          y = z$y[1:2],
          xend = z$x[2:3],
          yend = z$y[2:3]
        )
      )
    }

    connection_layers <- list(geom_segment(
      data = segments,
      aes(x = x, y = y, xend = xend, yend = yend),
      colour = "grey65",
      linewidth = 0.4,
      alpha = 0.5
    ))
  }

  # 6. Build layers once and choose their drawing order -----------------------
  loading_layers <- list(
    geom_segment(
      data = loadings,
      aes(x = 0, y = 0, xend = x, yend = y),
      colour = arrow_colour,
      linewidth = 0.6,
      alpha = 0.5,
      arrow = grid::arrow(length = grid::unit(0.25, "cm"))
    ),
    geom_text_repel(
      data = loadings,
      aes(x = x * 1.08, y = y * 1.08, label = label),
      colour = arrow_colour,
      size = 4.5,
      max.overlaps = Inf,
      seed = 1,
      segment.color = NA
    )
  )

  if (loadings_above_background) {
    profile_groups <- list(
      background = scores[!scores$highlighted, , drop = FALSE],
      highlighted = scores[scores$highlighted, , drop = FALSE]
    )
  } else {
    profile_groups <- list(all = scores)
  }

  profile_layers <- list()
  for (group in names(profile_groups)) {
    profile_layers[[group]] <- list(
      geom_point(
        data = profile_groups[[group]],
        aes(x = x, y = y, colour = display_colour, shape = category, size = category),
        alpha = 0.85
      ),
      geom_text_repel(
        data = profile_groups[[group]],
        aes(x = x, y = y, label = label, colour = display_colour),
        show.legend = FALSE,
        fontface = "bold",
        size = 5,
        max.overlaps = Inf,
        seed = 123,
        box.padding = 0.4,
        point.padding = 0.3,
        segment.color = "grey60"
      )
    )
  }

  if (loadings_above_background) {
    p <- ggplot() +
      profile_layers$background +
      loading_layers +
      connection_layers +
      profile_layers$highlighted
  } else {
    p <- ggplot() +
      connection_layers +
      loading_layers +
      profile_layers$all
  }

  p <- p +
    scale_colour_manual(
      name = legend_title,
      values = c(colours, background = background_colour),
      breaks = names(colours),
      labels = category_labels,
      drop = FALSE
    ) +
    scale_shape_manual(
      name = legend_title,
      values = shapes,
      breaks = names(shapes),
      labels = category_labels,
      drop = FALSE
    ) +
    scale_size_manual(
      name = legend_title,
      values = sizes,
      breaks = names(sizes),
      labels = category_labels,
      drop = FALSE
    ) + 
    guides(
      colour = guide_legend(title.position = "top", nrow = 2, byrow = TRUE),
      shape  = guide_legend(title.position = "top", nrow = 2, byrow = TRUE),
      size   = guide_legend(title.position = "top", nrow = 2, byrow = TRUE)
    )+
    coord_cartesian(clip = "off")  +
    theme_bw(base_size = 18) +
    theme(
      panel.grid.minor = element_blank(),
      legend.position = "bottom",
      legend.title = element_text(face = "bold")
    )

  # 7. Automatic axes and variance-explained labels ---------------------------
  percent <- 100 * pr$sdev^2 / sum(pr$sdev^2)

  p +
    
    scale_x_continuous(expand = expansion(mult = 0.15)) +
    scale_y_continuous(expand = expansion(mult = 0.15)) +
    
    labs(
      title = title,
      x = sprintf("PC%d (%.1f%%)", pc[1], percent[pc[1]]),
      y = sprintf("PC%d (%.1f%%)", pc[2], percent[pc[2]])
    )
}
