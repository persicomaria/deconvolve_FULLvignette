visualize_groups <- function(df, 
                             groupX_index,
                             groupY_index,
                             cluster_labels,
                             method = "PCA",
                             perplexity = 10,
                             seed = 123) {
  set.seed(seed)

  # Combine both groups
  combined <- df[, c(groupX_index, groupY_index)]
  combined_t <- t(combined)

  # Remove zero-variance features
  variances <- apply(combined_t, 2, var)
  non_constant <- which(variances > 0)
  combined_t <- combined_t[, non_constant]

  # Labels and metadata
  labels <- colnames(combined)
  is_patient <- seq_along(labels) %in% (length(groupX_index)+1):(length(groupX_index)+length(groupY_index))
  group_type <- ifelse(is_patient, "patient", "healthy")

  cluster_vector <- rep(NA, length(labels))
  cluster_vector[group_type == "patient"] <- cluster_labels

  metadata <- data.frame(
    ID = labels,
    Group = group_type,
    Cluster = factor(cluster_vector, levels = sort(unique(na.omit(cluster_vector))))
  )

  # Dimensionality reduction
  if (method == "PCA") {
    pca <- prcomp(combined_t, center = TRUE, scale. = TRUE)
    dim_red <- as.data.frame(pca$x[, 1:2])
    colnames(dim_red) <- c("Dim1", "Dim2")
  } else if (method == "TSNE") {
    if (!require(Rtsne)) install.packages("Rtsne", quiet = TRUE)
    library(Rtsne)
    tsne <- Rtsne(combined_t, dims = 2, perplexity = perplexity, verbose = FALSE)
    dim_red <- as.data.frame(tsne$Y)
    colnames(dim_red) <- c("Dim1", "Dim2")
  } else {
    stop("Unsupported method. Use 'PCA' or 'TSNE'.")
  }

  plot_data <- cbind(dim_red, metadata)

  library(ggplot2)
  p <- ggplot(plot_data, aes(x = Dim1, y = Dim2)) +
    geom_point(aes(color = Cluster, shape = Group), size = 3, alpha = 0.8) +
    geom_text(aes(label = ID), vjust = -1, size = 3) +
    scale_shape_manual(values = c("healthy" = 17, "patient" = 16)) +
    scale_color_manual(values = c("black", RColorBrewer::brewer.pal(8, "Set2"))) +
    theme_minimal() +
    labs(title = paste("Group Visualization -", method),
         color = "Cluster", shape = "Group") +
    theme(legend.position = "bottom")

  print(p)
}
# Simulate toy data
#set.seed(1)
#df <- as.data.frame(matrix(rnorm(50 * 54), nrow = 50))
#colnames(df)[1:32] <- paste0("healthy_", 1:32)
#colnames(df)[33:54] <- paste0("pat_", 1:22)
# Assume df and result already exist
#visualize_groups(
#  df = df,
#  groupX_index = 1:32,
#  groupY_index = 33:54,
#  cluster_labels = result$cluster_labels,
#  method = "PCA"  # or "TSNE"
#)
