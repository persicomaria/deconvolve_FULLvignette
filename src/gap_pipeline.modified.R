
# gap_pipeline.R
# Reusable functions to analyze a KEGG gap matrix (rows = individual pairs, cols = KEGG modules)

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(pheatmap)
  library(readr)
  library(tibble)
  library(stringr)
  library(stats)
})

#------------------------------
# 1) Load
#------------------------------
load_gap_matrix <- function(path, rownames_col = 1) {
  # Reads a CSV exported from R via write.csv (which includes row names in the first column)
  df <- readr::read_csv(path, show_col_types = FALSE)
  if (!is.null(rownames_col)) {
    rn <- df[[rownames_col]]
    df <- df[, -rownames_col, drop = FALSE]
    mat <- as.matrix(df)
    rownames(mat) <- rn
  } else {
    mat <- as.matrix(df)
  }
  # Try to coerce everything to numeric (safely)
  storage.mode(mat) <- "numeric"
  return(mat)
}

#------------------------------
# 2) Tidy reshape
#------------------------------
to_long <- function(mat) {
  as.data.frame(mat) %>%
    tibble::rownames_to_column("pair") %>%
    tidyr::pivot_longer(-pair, names_to = "kegg_module", values_to = "gap")
}

#------------------------------
# 3) Summaries and ranking
#------------------------------
top_gaps_global <- function(mat, n = 50, decreasing = TRUE) {
  long <- to_long(mat)
  long %>%
    arrange(dplyr::desc(gap)) %>%
    head(n)
}

rank_by_individual <- function(mat, n = 10) {
  long <- to_long(mat)
  long %>%
    group_by(pair) %>%
    arrange(desc(gap), .by_group = TRUE) %>%
    slice_head(n = n) %>%
    ungroup()
}

rank_by_module <- function(mat, n = 10, agg = c("mean","median","max")) {
  agg <- match.arg(agg)
  long <- to_long(mat)
  summary <- long %>%
    group_by(kegg_module) %>%
    summarise(
      mean_gap = mean(gap, na.rm = TRUE),
      median_gap = median(gap, na.rm = TRUE),
      max_gap = max(gap, na.rm = TRUE),
      .groups = "drop"
    )
  if (agg == "mean") {
    summary %>% arrange(desc(mean_gap)) %>% slice_head(n = n)
  } else if (agg == "median") {
    summary %>% arrange(desc(median_gap)) %>% slice_head(n = n)
  } else {
    summary %>% arrange(desc(max_gap)) %>% slice_head(n = n)
  }
}

overall_deviation_by_individual <- function(mat, fun = c("L2","L1","mean_abs","max_abs")) {
  fun <- match.arg(fun)
  apply(mat, 1, function(x) {
    x <- as.numeric(x)
    if (fun == "L2") return(sqrt(sum(x^2, na.rm = TRUE)))
    if (fun == "L1") return(sum(abs(x), na.rm = TRUE))
    if (fun == "mean_abs") return(mean(abs(x), na.rm = TRUE))
    if (fun == "max_abs") return(max(abs(x), na.rm = TRUE))
  })
}

#------------------------------
# 4) Filtering helpers
#------------------------------
filter_threshold <- function(mat, threshold, direction = c("abs", "pos", "neg")) {
  direction <- match.arg(direction)
  if (direction == "abs") keep <- abs(mat) >= threshold
  if (direction == "pos") keep <- mat >= threshold
  if (direction == "neg") keep <- mat <= -threshold
  mat[keep] <- mat[keep]
  mat[!keep] <- NA_real_
  mat
}

#------------------------------
# 5) Visualizations
#------------------------------
plot_gap_hist <- function(mat, bins = 60, title = "Distribution of gap values") {
  long <- to_long(mat)
  ggplot(long, aes(x = gap)) +
    geom_histogram(bins = bins, na.rm = TRUE) +
    theme_minimal() +
    labs(title = title, x = "Gap (start - ref, module-restricted)", y = "Count")
}

plot_top_heatmap <- function(mat, top_modules = 30, top_pairs = 50, scale_rows = FALSE, clustering = TRUE) {
  # Select top modules by mean absolute gap
  mod_idx <- order(colMeans(abs(mat), na.rm = TRUE), decreasing = TRUE)
  sel_mods <- colnames(mat)[head(mod_idx, top_modules)]
  # Select top pairs by mean absolute gap
  pair_idx <- order(rowMeans(abs(mat), na.rm = TRUE), decreasing = TRUE)
  sel_pairs <- rownames(mat)[head(pair_idx, top_pairs)]
  sub <- mat[sel_pairs, sel_mods, drop = FALSE]
  pheatmap::pheatmap(sub, scale = ifelse(scale_rows, "row", "none"), cluster_rows = clustering, cluster_cols = clustering, silent = TRUE)
}
# Visualization and modeling parameters
top_modules_for_heatmap <- 30
top_pairs_for_heatmap   <- 50
pca_top_modules         <- 50
hclust_k                <- 3
kmeans_k                <- 3

plot_top_heatmap(gap_mat, top_modules = top_modules_for_heatmap, top_pairs = top_pairs_for_heatmap, scale_rows = TRUE, clustering = TRUE)

pdf("heatmap_gap_dRef_dStart_matrix_SmatRelease2023.pdf", height = 15, width=58)
plot_top_heatmap(gap_mat, top_modules = top_modules_for_heatmap, top_pairs = top_pairs_for_heatmap, scale_rows = TRUE, clustering = TRUE)
dev.off()
dim(gap_mat)

pca_res <- pca_on_gaps(gap_mat, top_modules = pca_top_modules)
pr <- pca_res$prcomp
scores <- as.data.frame(pr$x) %>% tibble::rownames_to_column("pair")
pdf("pca_gap_dRef_dStart_matrix_SmatRelease2023.pdf", height = 15, width=58)
ggplot(scores, aes(PC1, PC2, label = pair)) +
  geom_point() +
  ggrepel::geom_text_repel(size = 2, max.overlaps = 50) +
  theme_minimal() +
  labs(title = "PCA of gap profiles (top modules)", subtitle = paste("Top modules:", pca_top_modules))
dev.off()
#------------------------------
# 6) Stratification
#------------------------------
pca_on_gaps <- function(mat, center = TRUE, scale. = TRUE, top_modules = NULL) {
  use_mat <- mat
  if (!is.null(top_modules)) {
    # If numeric, treat as count; if character, as id vector
    if (is.numeric(top_modules)) {
      mod_idx <- order(colMeans(abs(mat), na.rm = TRUE), decreasing = TRUE)
      sel_mods <- colnames(mat)[head(mod_idx, top_modules)]
    } else {
      sel_mods <- intersect(colnames(mat), top_modules)
    }
    use_mat <- mat[, sel_mods, drop = FALSE]
  }
  # Remove columns with all NA and rows with all NA
  use_mat <- use_mat[, colSums(!is.na(use_mat)) > 0, drop = FALSE]
  use_mat <- use_mat[rowSums(!is.na(use_mat)) > 0, , drop = FALSE]
  # Impute remaining NAs with column medians
  for (j in seq_len(ncol(use_mat))) {
    col <- use_mat[, j]
    if (anyNA(col)) {
      med <- median(col, na.rm = TRUE)
      col[is.na(col)] <- med
      use_mat[, j] <- col
    }
  }
  pr <- stats::prcomp(use_mat, center = center, scale. = scale.)
  list(prcomp = pr, data = use_mat)
}

cluster_rows_hclust <- function(mat, k = 2, method = "euclidean", linkage = "ward.D2", top_modules = NULL) {
  use_mat <- mat
  if (!is.null(top_modules)) {
    if (is.numeric(top_modules)) {
      mod_idx <- order(colMeans(abs(mat), na.rm = TRUE), decreasing = TRUE)
      sel_mods <- colnames(mat)[head(mod_idx, top_modules)]
    } else {
      sel_mods <- intersect(colnames(mat), top_modules)
    }
    use_mat <- mat[, sel_mods, drop = FALSE]
  }
  # Impute NAs with column medians
  for (j in seq_len(ncol(use_mat))) {
    col <- use_mat[, j]
    if (anyNA(col)) {
      med <- median(col, na.rm = TRUE)
      col[is.na(col)] <- med
      use_mat[, j] <- col
    }
  }
  d <- dist(use_mat, method = method)
  hc <- hclust(d, method = linkage)
  cut <- cutree(hc, k = k)
  list(hclust = hc, cutree = cut)
}

kmeans_rows <- function(mat, k = 3, nstart = 20, top_modules = NULL) {
  use_mat <- mat
  if (!is.null(top_modules)) {
    if (is.numeric(top_modules)) {
      mod_idx <- order(colMeans(abs(mat), na.rm = TRUE), decreasing = TRUE)
      sel_mods <- colnames(mat)[head(mod_idx, top_modules)]
    } else {
      sel_mods <- intersect(colnames(mat), top_modules)
    }
    use_mat <- mat[, sel_mods, drop = FALSE]
  }
  # Impute NAs with column medians
  for (j in seq_len(ncol(use_mat))) {
    col <- use_mat[, j]
    if (anyNA(col)) {
      med <- median(col, na.rm = TRUE)
      col[is.na(col)] <- med
      use_mat[, j] <- col
    }
  }
  km <- kmeans(use_mat, centers = k, nstart = nstart)
  km
}

#------------------------------
# 7) Convenience: Full analysis wrapper
#------------------------------
run_full_analysis <- function(mat,
                              top_modules_for_heatmap = 30,
                              top_pairs_for_heatmap = 50,
                              pca_top_modules = 50,
                              hclust_k = 3,
                              kmeans_k = 3,
                              threshold = NULL,
                              threshold_direction = c("abs","pos","neg")) {
  threshold_direction <- match.arg(threshold_direction)
  orig_mat <- mat
  if (!is.null(threshold)) {
    mat <- filter_threshold(mat, threshold = threshold, direction = threshold_direction)
  }
  
  # Summaries
  dev_L2 <- overall_deviation_by_individual(orig_mat, "L2")
  dev_meanabs <- overall_deviation_by_individual(orig_mat, "mean_abs")
  dev_df <- tibble(pair = names(dev_L2), L2 = as.numeric(dev_L2), mean_abs = as.numeric(dev_meanabs)) %>%
    arrange(desc(L2))
  
  # Rankings
  top_g <- top_gaps_global(orig_mat, n = 50)
  top_mod_mean <- rank_by_module(orig_mat, n = 30, agg = "mean")
  
  # PCA
  pca_res <- pca_on_gaps(orig_mat, top_modules = pca_top_modules)
  
  # Clustering
  hc_res <- cluster_rows_hclust(orig_mat, k = hclust_k, top_modules = pca_top_modules)
  km_res <- kmeans_rows(orig_mat, k = kmeans_k, top_modules = pca_top_modules)
  
  # Plots (returned as ggplot objects or pheatmap grob)
  hist_plot <- plot_gap_hist(orig_mat)
  hm <- plot_top_heatmap(orig_mat, top_modules = top_modules_for_heatmap, top_pairs = top_pairs_for_heatmap, scale_rows = TRUE, clustering = TRUE)
  
  return(list(
    dev_table = dev_df,
    top_gaps = top_g,
    top_modules_mean = top_mod_mean,
    pca = pca_res,
    hclust = hc_res,
    kmeans = km_res,
    histogram = hist_plot,
    heatmap = hm
  ))
}
