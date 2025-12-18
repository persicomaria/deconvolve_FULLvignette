#pca_res <- pca_on_gaps(indi2km,
#                       top_modules = 50,
#                       pcRange = 1:2,
#                       method = "pca")



# Build group labels from rownames
#group_labels <- ifelse(grepl("^hea", rownames(indi2km)), "Healthy", "Patient")

#pca_res <- pca_on_gaps(indi2km,
#                       top_modules = 50,
#                       pcRange = 1:2,
#                       method = "plsda",
#                       group_labels = group_labels)
cluster_topkm_expanded <- function(indi2km, 
                                   n_row_clu,
                                   n_col_clu,
                                   topMod,
                                   topModSort,
                                   visualize = TRUE,
                                   exp_flag,
                                   pcRange = 1:2,
                                   method = c("pca", "plsda"),
                                   group_labels = NULL,
                                   nDim = NULL) {
  source("~/deconvolve_github_persicomaria/FULL/codechuncks/src/pca_on_IndiBydvecKEGGmod_biplot.R")
  library(dplyr)
  library(tidyr)
  load("~/deconvolve_github_persicomaria/FULL/codechuncks/DataRR/keggModuleData.rda")
  
  method <- match.arg(method)
  
  # --- Run PCA or PLS-DA
  pca_res <- pca_on_gaps(indi2km,
                         center = TRUE,
                         scale. = TRUE,
                         top_modules = topMod,
                         pcRange = pcRange,
                         method = method,
                         group_labels = group_labels)
  
  scores <- pca_res$scores
  
  # --- Choose dimensionality for proximity
  if (!is.null(nDim)) {
    ## recompute proximity with nDim dimensions instead of pcRange
    indiv_coords <- as.matrix(pca_res$scores[, 2:(nDim + 1)]) # skip "pair" column
    mod_coords   <- as.matrix(pca_res$loadings[, 2:(nDim + 1)])
    rownames(indiv_coords) <- pca_res$scores$pair
    rownames(mod_coords)   <- pca_res$loadings$kegg_module
    
    proximity <- matrix(NA, nrow = nrow(indiv_coords), ncol = nrow(mod_coords),
                        dimnames = list(rownames(indiv_coords), rownames(mod_coords)))
    for (i in seq_len(nrow(indiv_coords))) {
      for (j in seq_len(nrow(mod_coords))) {
        proximity[i, j] <- sum(indiv_coords[i, ] * mod_coords[j, ]) /
          (sqrt(sum(indiv_coords[i, ]^2)) * sqrt(sum(mod_coords[j, ]^2)))
      }
    }
  } else {
    ## use the proximity already computed inside pca_on_gaps
    proximity <- pca_res$proximity
  }
  
  # --- Row clustering
  d_rows <- dist(proximity, method = "euclidean")
  hc_rows <- hclust(d_rows, method = "ward.D2")
  row_clusters <- cutree(hc_rows, k = n_row_clu)
  
  # --- Column clustering
  d_cols <- dist(t(proximity), method = "euclidean")
  hc_cols <- hclust(d_cols, method = "ward.D2")
  col_clusters <- cutree(hc_cols, k = n_col_clu)
  
  scores$cluster <- factor(row_clusters)
  
  ##@ Compute mean proximity per cluster × module
  cluster_module_prox <- aggregate(proximity, by = list(cluster = scores$cluster), mean)
  
  top_modules_per_cluster <- apply(cluster_module_prox[, -1], 1, function(x) {
    n <- min(topModSort, length(x))
    names(sort(x, decreasing = TRUE))[1:n]
  }, simplify = FALSE)
  
  names(top_modules_per_cluster) <- cluster_module_prox$cluster
  
  cluster_top_long <- stack(top_modules_per_cluster)
  colnames(cluster_top_long) <- c("module", "cluster")
  
  modules <- unique(as.vector(cluster_top_long$module))
  rownames(keggModuleDataListOf3Slots[[2]]) <- keggModuleDataListOf3Slots[[2]]$keggModulID
  kegg_info <- keggModuleDataListOf3Slots[[2]][modules, ]
  colnames(kegg_info) <- c("module","description","pathways","otherInfo")
  
  cluster_top_expanded <- cluster_top_long %>%
    left_join(kegg_info, by = c("module")) %>%
    group_by(cluster) %>%
    summarise(
      top_modules = paste(module, collapse = ", "),
      descriptions = paste(description, collapse = "; ")
    )
  
  scores <- scores %>% mutate(cluster = as.character(cluster))
  cluster_top_expanded <- cluster_top_expanded %>%
    mutate(cluster = as.character(cluster))
  
  output_table <- scores %>%
    select(pair, cluster) %>%
    left_join(cluster_top_expanded, by = "cluster")
  
  # --- Visualization
  if (visualize) {
    library(ComplexHeatmap)
    row_anno <- rowAnnotation(Cluster = factor(row_clusters))
    col_anno <- HeatmapAnnotation(Cluster = factor(col_clusters))
    
    ht <- Heatmap(proximity,
                  cluster_rows = hc_rows,
                  cluster_columns = hc_cols,
                  top_annotation = col_anno,
                  left_annotation = row_anno,
                  show_row_names = TRUE,
                  show_column_names = TRUE,
                  row_names_gp = gpar(fontfamily="sans", fontsize = 7.9),
                  column_names_gp = gpar(fontfamily="sans", fontsize = 8.1, col = 'black'),
                  row_names_side="left",
                  column_names_rot = 45,
                  name = "proximity indi kegg modules matrix")
    
    fn.partial1="ProximityHM_indi2KEGGmod_mat"
    fn.partial2="ClusteringResultsProximity_indi2KEGGmod"
    fn.full1=paste0(fn.partial1,"_",exp_flag,format(Sys.Date(), "%d_%B_%Y"),"_",format(Sys.time(), "%H_%M_%S"),".pdf")
    
    pdf(fn.full1,width=26,height=18)
    draw(ht)
    dev.off()
    
    fn.full2=paste0(fn.partial2,"_",format(Sys.Date(), "%d_%B_%Y"),"_",format(Sys.time(), "%H_%M_%S"),".rda")
    save(row_clusters,col_clusters,proximity,file=fn.full2)
    
    # PCA/PLS-DA visualization
    library("ggrepel")
    scores$indi <- scores$pair
    scores$group <- ifelse(grepl("^hea", scores$indi), "Healthy", "CRC")
    
    loadings <- as.data.frame(pca_res$loadings)
    loadings$var <- loadings$kegg_module
    
    scaling <- 50
    loadings_scaled <- loadings
    loadings_scaled[, pcRange + 1] <- loadings_scaled[, pcRange + 1] * scaling
    
    if (method == "pca") {
      var_explained <- (pca_res$prcomp$sdev^2 / sum(pca_res$prcomp$sdev^2)) * 100
      PCX_label <- paste0("PC", pcRange[1], " (", round(var_explained[pcRange[1]], 1), "%)")
      PCY_label <- paste0("PC", pcRange[2], " (", round(var_explained[pcRange[2]], 1), "%)")
    } else {
      PCX_label <- paste0("PLS", pcRange[1])
      PCY_label <- paste0("PLS", pcRange[2])
    }
    
    PCX <- colnames(scores)[pcRange[1] + 1]
    PCY <- colnames(scores)[pcRange[2] + 1]
    
    p <- ggplot(scores, aes(x = !!sym(PCX), y = !!sym(PCY), color = cluster)) +
      geom_point(size = 3) +
      geom_text_repel(aes(label = indi, color = cluster), max.overlaps = Inf) +
      geom_segment(data = loadings_scaled,
                   aes(x = 0, y = 0, xend = !!sym(PCX), yend = !!sym(PCY)),
                   arrow = arrow(length = unit(0.2, "cm")),
                   color = "grey90") +
      geom_text_repel(data = loadings_scaled,
                      aes(x = !!sym(PCX), y = !!sym(PCY), label = var),
                      color = "grey50") +
      coord_fixed(ratio=1,xlim = c(-20, 15),ylim = c(-15, 15)) +
      theme_minimal() +
      labs(title = paste0(exp_flag, " ", toupper(method), " Biplot with Clustering (k=", n_row_clu, ")"),
           x = PCX_label, y = PCY_label, color = "Cluster")
    
    fn.partial3="pca_on_indi2KEGGmod_mat_improved_PCX_PCY.pdf"
    fn.full3=paste0(fn.partial3,"_",exp_flag,format(Sys.Date(), "%d_%B_%Y"),"_",format(Sys.time(), "%H_%M_%S"),".pdf")
    pdf(fn.full3,width=26,height=16)
    plot(p)
    dev.off()
  }
  
  return(list(
    output_table = output_table,
    modules = modules,
    proximity = proximity
  ))
}
