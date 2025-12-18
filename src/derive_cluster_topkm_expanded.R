#usage
#indi2km<-indi2KEGGmod_mat_smatRelease2023_filtVarUp250
#topMod=50
#topModSort=5
#res_out_table=list()
#for(i in 1:length(i2km.list)){
  
  #res_out_table[[i]] <- cluster_topkm_expanded(indi2km , n_row_clu= 6,n_col_clu=6,topMod=50,topModSort=5)
#}
# 
cluster_topkm_expanded <- function(indi2km , n_row_clu,n_col_clu,topMod,topModSort) {
  source("~/deconvolve_github_persicomaria/FULL/codechuncks/src/pca_on_IndiBydvecKEGGmod_biplot.R")
  library(dplyr)
  library(tidyr)
  load("~/deconvolve_github_persicomaria/FULL/codechuncks/DataRR/keggModuleData.rda")
  pca_res <- pca_on_gaps(indi2km, top_modules = topMod,)
  
  scores<-pca_res$scores
  proximity<-pca_res$proximity
 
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
  
  top_modules_per_cluster <- apply(cluster_module_prox[,-1], 1, function(x) {
    n <- min(topModSort, length(x))  # make sure we don't ask for more than available
    names(sort(x, decreasing = TRUE))[1:n]
  }, simplify = FALSE)
  
  # Ensure it's a list, not a matrix
  #top_modules_per_cluster_bis <- split(unlist(top_modules_per_cluster), 
                                  # cluster_module_prox[,1])#row(top_modules_per_cluster_matrix)[,1])
 
  # Add cluster IDs as names
  names(top_modules_per_cluster) <- cluster_module_prox$cluster
  #str(top_modules_per_cluster)
  
  # Convert list -> long dataframe
  cluster_top_long <- stack(top_modules_per_cluster)
  colnames(cluster_top_long) <- c("module", "cluster")
  
  modules <- unique(as.vector(cluster_top_long$module))
  
  rownames(keggModuleDataListOf3Slots[[2]])<-keggModuleDataListOf3Slots[[2]]$keggModulID
  
  kegg_info<-keggModuleDataListOf3Slots[[2]][modules,]
  
  colnames(kegg_info)<-c("module","description","pathways","otherInfo")
  
  #knitr::kable(x, "simple", digits = getOption("digits"), row.names = NA,
   #            col.names = NA, align="c", caption = "kegg module description for kegg modules in proximity matrix",
    #           label = NULL, format.args = list(), escape = TRUE)
  
  # Merge with KEGG descriptions
  cluster_top_expanded <- cluster_top_long %>%
    left_join(kegg_info, by = c("module")) %>%
    group_by(cluster) %>%
    summarise(
      top_modules = paste(module, collapse = ", "),
      descriptions = paste(description, collapse = "; ")
    )
  
  # Ensure same type for join
  scores <- scores %>%
    mutate(cluster = as.character(cluster))
  
  cluster_top_expanded <- cluster_top_expanded %>%
    mutate(cluster = as.character(cluster))
 
  ##@ Final table: individuals + cluster + KEGG modules + descriptions
  output_table <- scores %>%
    select(pair, cluster) %>%
    left_join(cluster_top_expanded, by = "cluster")
  
  return(list(
    output_table = output_table,
    modules = modules
  ))
  
  }
