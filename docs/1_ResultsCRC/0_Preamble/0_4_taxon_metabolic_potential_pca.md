# Taxon-specific metabolic potential across the S matrix


- [Purpose](#purpose)
- [Workflow](#workflow)
- [Inputs and setup](#inputs-and-setup)
- [PCA and clustering](#pca-and-clustering)
- [Taxon labels](#taxon-labels)
  - [Cluster representatives](#cluster-representatives)
  - [Boundary taxa and highlighted
    strains](#boundary-taxa-and-highlighted-strains)
- [Compound loadings](#compound-loadings)
- [Prepare both projections](#prepare-both-projections)
- [Taxon metabolic-potential
  profiles](#taxon-metabolic-potential-profiles)
- [Outputs](#outputs)
  - [PC1 and PC2](#pc1-and-pc2)
  - [PC2 and PC3](#pc2-and-pc3)
- [Reproducibility](#reproducibility)

# Purpose

Which taxa have similar metabolic potential, and which compounds
contribute most strongly to the first three principal components? Each
point represents one taxon from the S matrix. The analysis precedes the
reconstruction of individual communities and uses no patient-level data.

# Workflow

``` mermaid
flowchart TD
  S["S matrix and annotation dictionaries"] --> X["Keep rows with nonzero sums and transpose"]
  X --> P["Centred, unscaled PCA"]
  X --> D["Euclidean distances across all retained compounds"]
  D --> H["Ward.D2 clustering into 12 groups"]
  P --> B["Directional boundary taxa"]
  P --> L["Selected compound loadings"]
  P --> R["Cluster representatives"]
  H --> R
  H --> F["PC1–PC2 and PC2–PC3 plots"]
  B --> F
  L --> F
  R -. "Optional labels" .-> F
  F --> O["PDF, PNG and analysis tables"]
```

# Inputs and setup

Run from `docs/1_ResultsCRC/0_Preamble` with
`quarto render 04_taxon_metabolic_potential_pca.qmd --to gfm`. Use
`--to html` for the standalone report. Rendering requires `knitr`,
`ggplot2` and `ggrepel`.

| File under `data/`     | R object           | Role                |
|------------------------|--------------------|---------------------|
| `Smat2026.rda`         | `Smat2026`         | Compounds × taxa    |
| `newNAMS.rda`          | `newNAMS`          | Taxon ID to name    |
| `CHEMnamsKEGGCMPD.rda` | `CHEMnamsKEGGCMPD` | Compound ID to name |

``` r
library(ggplot2)
library(ggrepel)
roots <- c(params$work_dir, ".", Sys.getenv("QUARTO_PROJECT_DIR"))
valid <- nzchar(roots) & dir.exists(file.path(roots, params$chapter_dir))
if (!any(valid)) stop("Cannot locate the repository. Check work_dir and chapter_dir.")
root <- normalizePath(roots[which(valid)[1]], winslash = "/")
data_dir <- file.path(root, params$data_dir)
figure_dir <- file.path(root, params$chapter_dir, "figures")
results_dir <- file.path(root, params$chapter_dir, "results")
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)
stopifnot(dir.exists(figure_dir), dir.exists(results_dir))

load(file.path(data_dir, params$matrix_file))
load(file.path(data_dir, params$taxon_file))
load(file.path(data_dir, params$compound_file))

S.mat <- Smat2026
stopifnot(is.numeric(S.mat), all(is.finite(S.mat)), ncol(S.mat) >= 12,
          !is.null(rownames(S.mat)), !is.null(colnames(S.mat)))
keep <- rowSums(S.mat) != 0
S.mat <- S.mat[keep, , drop = FALSE]
taxon_names <- unname(newNAMS[colnames(S.mat)])
if (anyNA(taxon_names) || any(!nzchar(taxon_names)) || anyDuplicated(taxon_names))
  stop("Taxon names must be complete and unique. Check the taxon dictionary.")
knitr::kable(data.frame(taxa = ncol(S.mat), compounds = nrow(S.mat),
                        excluded = sum(!keep),
                        mapped_compounds = sum(rownames(S.mat) %in% names(CHEMnamsKEGGCMPD))))
```

| taxa | compounds | excluded | mapped_compounds |
|-----:|----------:|---------:|-----------------:|
|  314 |      4189 |        6 |             4020 |

# PCA and clustering

The original filter excludes compounds whose signed row sum is zero.
This also excludes rows with cancelling positive and negative entries.
PCA centres each retained compound without scaling its variance. The
archived figure reports 22.3% for PC1 and 12.0% for PC2.

``` r
X <- t(S.mat)
rownames(X) <- newNAMS[colnames(S.mat)]

pca_taxa <- prcomp(
  X,
  center = TRUE,
  scale. = FALSE
)

var_expl <- 100 *
  pca_taxa$sdev^2 /
  sum(pca_taxa$sdev^2)

stopifnot(ncol(pca_taxa$x) >= 3, all(is.finite(var_expl[1:3])))
reference <- c(22.3, 12.0)
knitr::kable(data.frame(component = paste0("PC", 1:3), archived_pct = c(reference, NA),
                        computed_pct = round(var_expl[1:3], 1)))
```

| component | archived_pct | computed_pct |
|:----------|-------------:|-------------:|
| PC1       |         22.3 |         22.4 |
| PC2       |         12.0 |         11.8 |
| PC3       |           NA |          9.3 |

``` r
if (any(round(var_expl[1:2], 1) != reference))
  warning("Explained variance differs from the archived figure. Check the S matrix.")
```

    Warning: Explained variance differs from the archived figure. Check the S
    matrix.

Cluster colours reflect Ward clustering of Euclidean distances in the
full compound space. Taxa close in the projection can therefore belong
to different clusters.

``` r
S.dist <- as.matrix(
  dist(
    X,
    method = "euclidean"
  )
)

rownames(S.dist) <- colnames(S.dist) <- rownames(X)


## 3. Ward clustering

hc_pca <- hclust(
  as.dist(S.dist),
  method = "ward.D2"
)

k_pca <- 12

clusters_pca <- cutree(
  hc_pca,
  k = k_pca
)

clusters_pca <- clusters_pca[
  rownames(X)
]


## 4. Cluster colours

cluster_ids_pca <- sort(
  unique(clusters_pca)
)

cluster_cols_pca <- grDevices::hcl.colors(
  length(cluster_ids_pca),
  palette = "Dark 3"
)

names(cluster_cols_pca) <- cluster_ids_pca

point_cols_pca <- cluster_cols_pca[
  as.character(clusters_pca)
]
```

# Taxon labels

## Cluster representatives

The number of representatives per cluster depends on cluster size and
genus diversity. We rescale their geometric mean to 2–8 labels and cap
the result at the number of genera. The first representative minimises
mean within-cluster distance across all compounds. Subsequent choices
combine centrality (60%) and separation in the displayed plane (40%).
Only one representative per genus is selected within each cluster.

``` r
cluster_info_pca <- do.call(
  rbind,
  lapply(
    cluster_ids_pca,
    function(cl) {

      taxa <- names(clusters_pca)[
        clusters_pca == cl
      ]

      genera <- sub(
        "_.*",
        "",
        taxa
      )

      data.frame(
        cluster = cl,
        n_taxa = length(taxa),
        n_genera = length(unique(genera)),
        stringsAsFactors = FALSE
      )
    }
  )
)


## 6. Number of representatives per cluster

cluster_info_pca$label_score <- sqrt(
  cluster_info_pca$n_taxa *
    cluster_info_pca$n_genera
)

min_labels <- 2
max_labels <- 8

if (diff(range(cluster_info_pca$label_score)) > 0) {

  cluster_info_pca$n_labels <- round(
    min_labels +
      (
        cluster_info_pca$label_score -
          min(cluster_info_pca$label_score)
      ) /
      diff(range(cluster_info_pca$label_score)) *
      (max_labels - min_labels)
  )

} else {

  cluster_info_pca$n_labels <- min_labels
}

cluster_info_pca$n_labels <- pmin(
  cluster_info_pca$n_labels,
  cluster_info_pca$n_genera
)


knitr::kable(cluster_info_pca, digits = 2)
```

| cluster | n_taxa | n_genera | label_score | n_labels |
|--------:|-------:|---------:|------------:|---------:|
|       1 |     42 |       22 |       30.40 |        6 |
|       2 |     49 |       13 |       25.24 |        6 |
|       3 |     32 |       23 |       27.13 |        6 |
|       4 |     14 |        5 |        8.37 |        3 |
|       5 |     33 |       23 |       27.55 |        6 |
|       6 |     47 |       35 |       40.56 |        8 |
|       7 |     17 |       11 |       13.67 |        4 |
|       8 |     40 |       10 |       20.00 |        5 |
|       9 |     10 |        7 |        8.37 |        3 |
|      10 |      8 |        6 |        6.93 |        3 |
|      11 |      5 |        2 |        3.16 |        2 |
|      12 |     17 |        3 |        7.14 |        3 |

``` r
select_representatives <- function(scores) {
  representatives_pca <- lapply(
    cluster_ids_pca,
    function(cl) {

      taxa <- names(clusters_pca)[
        clusters_pca == cl
      ]

      n_select <- cluster_info_pca$n_labels[
        cluster_info_pca$cluster == cl
      ]

      Dcl <- S.dist[
        taxa,
        taxa,
        drop = FALSE
      ]

      mean_dist <- rowMeans(Dcl)

      candidate_df <- data.frame(
        taxon = taxa,
        genus = sub("_.*", "", taxa),
        centrality = mean_dist[taxa],
        x = scores[taxa, 1],
        y = scores[taxa, 2],
        stringsAsFactors = FALSE
      )

      r <- range(candidate_df$centrality)

      if (diff(r) > 0) {

        candidate_df$centrality_score <-
          1 -
          (
            candidate_df$centrality -
              r[1]
          ) /
          diff(r)

      } else {

        candidate_df$centrality_score <- 1
      }

      first <- candidate_df$taxon[
        which.max(candidate_df$centrality_score)
      ]

      selected <- first
      used_genera <- sub("_.*", "", first)

      while (
        length(selected) < n_select &&
        any(!(candidate_df$genus %in% used_genera))
      ) {

        available <- candidate_df[
          !(candidate_df$genus %in% used_genera),
          ,
          drop = FALSE
        ]

        d_to_selected <- sapply(
          available$taxon,
          function(tx) {

            dx <- scores[selected, 1] -
              scores[tx, 1]

            dy <- scores[selected, 2] -
              scores[tx, 2]

            min(
              sqrt(
                dx^2 + dy^2
              )
            )
          }
        )

        if (
          length(d_to_selected) > 1 &&
          diff(range(d_to_selected)) > 0
        ) {

          spatial_score <-
            (
              d_to_selected -
                min(d_to_selected)
            ) /
            diff(range(d_to_selected))

        } else {

          spatial_score <- rep(
            1,
            length(d_to_selected)
          )
        }

        score <-
          0.60 * available$centrality_score +
          0.40 * spatial_score

        chosen <- available$taxon[
          which.max(score)
        ]

        selected <- c(
          selected,
          chosen
        )

        used_genera <- c(
          used_genera,
          sub("_.*", "", chosen)
        )
      }

      selected
    }
  )

  names(representatives_pca) <- paste0(
    "Cluster_",
    cluster_ids_pca
  )
  unique(unlist(representatives_pca, use.names = FALSE))
}
```

## Boundary taxa and highlighted strains

In each projection, take the 12 largest projections along each direction
from 0° through 355° in 1° steps and pool the selected taxa. The two
highlighted strains are matched by exact name. Set
`show_representatives: true` to label cluster representatives as well.

``` r
taxa_of_interest <- c(
  "Mediterraneibacter_gnavus_ATCC_29149",
  "Akkermansia_muciniphila_ATCC_BAA-835"
)

select_boundary <- function(scores) {
  angle <- (0:355) * pi / 180
  projection <- scores %*% rbind(cos(angle), sin(angle))
  idx <- apply(projection, 2, function(z) order(z, decreasing = TRUE)[1:12])
  rownames(scores)[unique(as.vector(idx))]
}
```

# Compound loadings

At 20° intervals, find the closest observed loading direction and select
the longest vector within 3° of that direction. Repeated selections are
merged. A square-root transformation compresses arrow lengths while
preserving direction. The exported tables retain the original
coefficients for the two components shown in each panel.

``` r
select_loadings <- function(loadings, scores) {
  magnitude <- sqrt(rowSums(loadings^2))
  keep <- magnitude > 0
  z <- loadings[keep, , drop = FALSE]
  magnitude <- magnitude[keep]
  angle <- (atan2(z[, 2], z[, 1]) * 180 / pi + 360) %% 360
  distance <- function(a, b) abs((a - b + 180) %% 360 - 180)
  idx <- unique(vapply(seq(0, 340, 20), function(target) {
    closest <- which.min(distance(angle, target))
    local <- which(distance(angle, angle[closest]) <= 3)
    local[which.max(magnitude[local])]
  }, integer(1)))
  idx <- idx[order(angle[idx])]
  z <- z[idx, , drop = FALSE]
  ids <- rownames(z)
  compound <- as.character(CHEMnamsKEGGCMPD[ids])
  missing <- is.na(compound) | !nzchar(compound)
  compound[missing] <- ids[missing]
  transformed <- z / sqrt(magnitude[idx])
  span <- function(x) diff(range(x))
  scale_factor <- 0.75 * min(apply(scores, 2, span) / apply(transformed, 2, span))
  stopifnot(is.finite(scale_factor), scale_factor > 0)
  plot_xy <- transformed * scale_factor
  colnames(transformed) <- paste0(colnames(z), "_transformed")
  colnames(plot_xy) <- paste0(colnames(z), "_plot")
  data.frame(metabolite = ids, z, angle = angle[idx], length = magnitude[idx],
             compound_name = compound, transformed, plot_xy, row.names = NULL)
}
```

# Prepare both projections

Both panels share the PCA fit, cluster assignments and colours. Boundary
taxa, representatives and arrows are selected independently in each
plane. The optional compact layout labels the outermost taxon in each of
12 directions, plus highlighted strains and any requested
representatives. All points and selected compound arrows remain visible.

``` r
make_panel <- function(axes) {
  pcs <- paste0("PC", axes)
  scores <- pca_taxa$x[, axes, drop = FALSE]
  loadings <- pca_taxa$rotation[, axes, drop = FALSE]
  stopifnot(identical(colnames(scores), pcs), identical(colnames(loadings), pcs),
            identical(rownames(scores), names(clusters_pca)))
  taxa <- rownames(scores)
  reps <- select_representatives(scores)
  boundary <- select_boundary(scores)
  special <- taxa %in% taxa_of_interest
  if (!all(taxa_of_interest %in% taxa))
    warning("Missing highlighted strains: ", paste(setdiff(taxa_of_interest, taxa), collapse = ", "))
  directions <- seq(0, 330, by = 30) * pi / 180
  outer_idx <- apply(scores %*% rbind(cos(directions), sin(directions)), 2, which.max)
  always <- special | (params$show_representatives & taxa %in% reps)
  tab <- data.frame(taxon_id = colnames(S.mat), taxon = taxa, scores,
                    cluster = unname(clusters_pca), representative = taxa %in% reps,
                    boundary = taxa %in% boundary, highlighted = special,
                    labelled = always | taxa %in% boundary)
  tab$manuscript_label <- if (params$compact_labels) always | taxa %in% taxa[outer_idx] else tab$labelled
  list(pcs = pcs, axes = axes, taxa = tab, arrows = select_loadings(loadings, scores),
       titles = sprintf("%s (%.1f%%)", pcs, var_expl[axes]))
}
panels <- list(PC1_PC2 = make_panel(1:2), PC2_PC3 = make_panel(2:3))
stopifnot(identical(panels[[1]]$taxa$PC2, panels[[2]]$taxa$PC2),
          identical(panels[[1]]$titles[2], panels[[2]]$titles[1]))
knitr::kable(do.call(rbind, lapply(panels, function(p) {
  with(p$taxa, data.frame(taxa = nrow(p$taxa), representatives = sum(representative),
                         boundary = sum(boundary), highlighted = sum(highlighted),
                         manuscript_labels = sum(manuscript_label), arrows = nrow(p$arrows)))
})))
```

|         | taxa | representatives | boundary | highlighted | manuscript_labels | arrows |
|:--------|-----:|----------------:|---------:|------------:|------------------:|-------:|
| PC1_PC2 |  314 |              55 |       68 |           2 |                70 |     18 |
| PC2_PC3 |  314 |              55 |       70 |           2 |                72 |     18 |

# Taxon metabolic-potential profiles

Outlined circles mark labelled taxa. Diamonds highlight
*Mediterraneibacter gnavus* ATCC 29149 and *Akkermansia muciniphila*
ATCC BAA-835. Burgundy arrows show selected compound loadings.

The full-size plots retain the original base R layout. The manuscript
versions use a shared label placement step for compounds and taxa.
`point_size` controls the base point size. At the specified print width,
`label_pt` controls ordinary labels and `highlight_pt` controls the two
highlighted strains. Set `compact_labels: true` to reduce crowding in
the manuscript panels.

``` r
draw_profiles <- function(panel) {
  scores <- as.matrix(panel$taxa[, panel$pcs, drop = FALSE])
  rownames(scores) <- panel$taxa$taxon
  ii_rep <- which(panel$taxa$labelled & !panel$taxa$highlighted)
  ii_special <- which(panel$taxa$highlighted)
  selected_loadings <- panel$arrows
  par(
    mar = c(5, 5, 2, 2)
  )


  ## All taxa
  plot(
    scores[, 1],
    scores[, 2],

    pch = 16,
    cex = 1.2,

    col = point_cols_pca,

    xlab = panel$titles[1],
    ylab = panel$titles[2],

    main = "Taxon metabolic-potential profiles",
    las = 1
  )

  abline(
    h = 0,
    v = 0,
    lty = 2,
    col = "grey85"
  )


  ## Loadings

  loading_col <- "#7A1F3D"

  arrows(
    0,
    0,

    selected_loadings[[paste0(panel$pcs[1], "_plot")]],
    selected_loadings[[paste0(panel$pcs[2], "_plot")]],

    length = 0.08,
    lwd = 1.5,

    col = loading_col
  )

  if (length(selected_loadings$compound_name) > 0L) text(
    selected_loadings[[paste0(panel$pcs[1], "_plot")]],
    selected_loadings[[paste0(panel$pcs[2], "_plot")]],

    labels =
      selected_loadings$compound_name,

    pos = 3,
    cex = 0.8,

    col = loading_col,
    xpd = TRUE
  )


  ## Representative + boundary taxa

  if (length(ii_rep) > 0L) {
    points(
      scores[ii_rep, 1],
      scores[ii_rep, 2],

      pch = 21,
      cex = 1.7,
      lwd = 1.3,

      bg = point_cols_pca[
        ii_rep
      ]
    )

    text(
      scores[ii_rep, 1],
      scores[ii_rep, 2],

      labels = gsub(
        "_",
        " ",
        rownames(scores)[ii_rep]
      ),

      pos = 3,
      cex = 0.8,

      xpd = TRUE
    )
  }


  ## Highlighted strains

  if (length(ii_special) > 0L) {
    points(
      scores[ii_special, 1],
      scores[ii_special, 2],

      pch = 23,
      cex = 2.1,
      lwd = 1.8,

      bg = point_cols_pca[
        ii_special
      ]
    )

    text(
      scores[ii_special, 1],
      scores[ii_special, 2],

      labels = gsub(
        "_",
        " ",
        rownames(scores)[ii_special]
      ),

      pos = 3,
      cex = 1.0,
      font = 2,

      xpd = TRUE
    )
  }


  ## Cluster legend

  legend(
    "bottomright",

    legend = paste(
      "Cluster",
      cluster_ids_pca
    ),

    col = cluster_cols_pca,

    pch = 16,
    pt.cex = 1.2,

    bty = "n",
    cex = 0.8
  )
}
```

``` r
manuscript_plot <- function(panel) {
  t <- panel$taxa
  t$x <- t[[panel$pcs[1]]]
  t$y <- t[[panel$pcs[2]]]
  t$group <- factor(t$cluster, levels = cluster_ids_pca)
  a <- panel$arrows
  a$x <- a[[paste0(panel$pcs[1], "_plot")]]
  a$y <- a[[paste0(panel$pcs[2], "_plot")]]
  burgundy <- "#7A1F3D"
  wrap <- function(x) vapply(x, function(z)
    paste(strwrap(z, width = 25), collapse = "\n"), character(1), USE.NAMES = FALSE)
  labs_t <- ifelse(t$manuscript_label, gsub("_", " ", t$taxon), "")
  labels <- data.frame(
    x = c(t$x, a$x), y = c(t$y, a$y),
    label = wrap(c(labs_t, a$compound_name)),
    ink = c(rep("#202632", nrow(t)), rep(burgundy, nrow(a))),
    face = c(ifelse(t$highlighted, "bold.italic", "italic"), rep("plain", nrow(a))),
    pt = c(ifelse(t$highlighted, params$highlight_pt, params$label_pt),
           rep(params$label_pt, nrow(a)))
  )
  ggplot() +
    geom_hline(yintercept = 0, linetype = 2, colour = "grey80", linewidth = 0.3) +
    geom_vline(xintercept = 0, linetype = 2, colour = "grey80", linewidth = 0.3) +
    geom_point(data = t, aes(x, y, fill = group), shape = 21,
               colour = "white", stroke = 0.16, size = params$point_size) +
    geom_segment(data = a, aes(xend = x, yend = y), x = 0, y = 0,
                 arrow = grid::arrow(length = grid::unit(1.2, "mm"), type = "closed"),
                 colour = burgundy, linewidth = 0.26) +
    geom_point(data = subset(t, manuscript_label & !highlighted),
               aes(x, y, fill = group), shape = 21, size = params$point_size * 1.25,
               stroke = 0.30, show.legend = FALSE) +
    geom_point(data = subset(t, highlighted), aes(x, y, fill = group),
               shape = 23, size = params$point_size * 1.65, stroke = 0.55, show.legend = FALSE) +
    geom_text_repel(data = labels, aes(x, y, label = label, colour = ink,
                    fontface = face, size = pt / 2.845276),
                    seed = 41, max.overlaps = Inf, max.time = 8, max.iter = 30000,
                    lineheight = 0.94, box.padding = 0.20, point.padding = 0.22,
                    min.segment.length = 0, segment.size = 0.16, segment.alpha = 0.52) +
    scale_colour_identity() + scale_size_identity() +
    scale_fill_manual(values = cluster_cols_pca, name = "Cluster",
                      guide = guide_legend(nrow = 1, override.aes = list(size = 3))) +
    scale_x_continuous(expand = expansion(mult = 0.14)) +
    scale_y_continuous(expand = expansion(mult = 0.13)) +
    coord_fixed() +
    labs(x = panel$titles[1], y = panel$titles[2]) +
    theme_classic(base_size = 10) +
    theme(legend.position = "bottom", legend.key.width = grid::unit(4, "mm"),
          legend.text = element_text(size = 8.5), axis.text = element_text(colour = "black"),
          axis.title = element_text(face = "bold"))
}
```

# Outputs

The `figures/` directory contains the full-size and manuscript PDF and
PNG files for both projections. The `results/` directory contains the
score and loading tables, variance explained and session information.
Unprefixed score and loading files correspond to PC1–PC2. Rendering
again replaces files with the same names, including when label settings
change.

``` r
save_profiles <- function(panel, device, filename, ...) {
  device(filename, width = 18, height = 18, ...)
  on.exit(dev.off())
  draw_profiles(panel)
}
for (id in names(panels)) {
  panel <- panels[[id]]
  base <- file.path(figure_dir, paste0("PCA_", id))
  stem <- paste0(base, "_boundary_plus_representatives")
  save_profiles(panel, pdf, paste0(stem, ".pdf"))
  save_profiles(panel, png, paste0(stem, ".png"), units = "in", res = 300)
  plot_ms <- manuscript_plot(panel)
  for (ext in c("pdf", "png")) {
    ggsave(paste0(base, "_manuscript.", ext), plot = plot_ms,
           width = params$manuscript_width_mm, height = params$manuscript_width_mm + 8,
           units = "mm", dpi = 300, bg = "white")
  }
  prefix <- if (id == "PC1_PC2") "" else paste0(id, "_")
  write.csv(panel$taxa, file.path(results_dir, paste0(prefix, "taxon_scores.csv")), row.names = FALSE)
  write.csv(panel$arrows, file.path(results_dir, paste0(prefix, "selected_loadings.csv")), row.names = FALSE)
}
write.csv(data.frame(component = seq_along(var_expl), percent = var_expl),
          file.path(results_dir, "variance_explained.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(results_dir, "sessionInfo.txt"))
```

## PC1 and PC2

<div id="fig-pc1-pc2">

<img src="figures/PCA_PC1_PC2_manuscript.png" style="width:100.0%" />

Figure 1: Taxa projected onto PC1 and PC2, coloured by Ward cluster.

</div>

## PC2 and PC3

<div id="fig-pc2-pc3">

<img src="figures/PCA_PC2_PC3_manuscript.png" style="width:100.0%" />

Figure 2: Taxa projected onto PC2 and PC3, coloured by Ward cluster.

</div>

# Reproducibility

``` r
sessionInfo()
```

    R version 4.6.1 (2026-06-24 ucrt)
    Platform: x86_64-w64-mingw32/x64
    Running under: Windows 11 x64 (build 26200)

    Matrix products: default
      LAPACK version 3.12.1

    locale:
    [1] LC_COLLATE=Czech_Czechia.utf8  LC_CTYPE=Czech_Czechia.utf8   
    [3] LC_MONETARY=Czech_Czechia.utf8 LC_NUMERIC=C                  
    [5] LC_TIME=Czech_Czechia.utf8    

    time zone: Europe/Prague
    tzcode source: internal

    attached base packages:
    [1] stats     graphics  grDevices utils     datasets  methods   base     

    other attached packages:
    [1] ggrepel_0.9.8 ggplot2_4.0.3

    loaded via a namespace (and not attached):
     [1] vctrs_0.7.3        cli_3.6.6          knitr_1.51         rlang_1.3.0       
     [5] xfun_0.59          otel_0.2.0         generics_0.1.4     textshaping_1.0.5 
     [9] S7_0.2.2           jsonlite_2.0.0     labeling_0.4.3     glue_1.8.1        
    [13] htmltools_0.5.9    ragg_1.5.2         scales_1.4.0       rmarkdown_2.31    
    [17] grid_4.6.1         tibble_3.3.1       evaluate_1.0.5     fastmap_1.2.0     
    [21] yaml_2.3.12        lifecycle_1.0.5    compiler_4.6.1     dplyr_1.2.1       
    [25] RColorBrewer_1.1-3 Rcpp_1.1.1-1.1     pkgconfig_2.0.3    rstudioapi_0.19.0 
    [29] systemfonts_1.3.2  farver_2.1.2       digest_0.6.39      R6_2.6.1          
    [33] tidyselect_1.2.1   pillar_1.11.1      magrittr_2.0.5     withr_3.0.2       
    [37] tools_4.6.1        gtable_0.3.6      
