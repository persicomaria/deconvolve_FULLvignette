
# gap_pipeline.R
# Reusable functions to analyze a KEGG gap matrix (rows = individual pairs, cols = KEGG modules)

#usage
#source("gap_pipeline.R")

#gap_mat <- load_gap_matrix("gap_matrix.csv", rownames_col = 1)
#"",             "M00015",          "M00028",     "M00029",              "M00047"
#"hea1_pat1",-62.0910298648702,-4.11549304575379,-10.6447168629809,2.9020923431653
#"hea1_pat10",7.50532442905077,24.4207384322971,-36.5521499891083,29.811875923114

# Quick look
#dim(gap_mat)
#hist_plot <- plot_gap_hist(gap_mat)

# Full analysis (returns tables, plots, PCA/clusters)
#res <- run_full_analysis(
#  gap_mat,
#  top_modules_for_heatmap = 30,
#  top_pairs_for_heatmap   = 50,
#  pca_top_modules         = 50,
#  hclust_k                = 3,
#  kmeans_k                = 3,
#  threshold               = NULL,   # e.g. set to 0.5 to mask small gaps
#  threshold_direction     = "abs"   # "abs", "pos", or "neg"
#)

# Example: see the top deviations
#res$dev_table %>% head(20)
#res$top_modules_mean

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

#--------
