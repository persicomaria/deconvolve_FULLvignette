generate_final_table <- function(scores, row_clusters, cluster_summary,
                                 exp_flag = "results", dataset_id = 1,
                                 outdir = ".") {
  library(dplyr)
  
  # Attach cluster assignments to scores
  scores <- scores %>%
    mutate(cluster = as.character(row_clusters))
  
  # 🔹 Collapse cluster_summary to one row per cluster
  cluster_summary_unique <- cluster_summary %>%
    group_by(cluster) %>%
    summarise(across(everything(), ~ paste(unique(.), collapse = "; ")), .groups = "drop")
  
  # 🔹 Join with scores
  output_table <- scores %>%
    select(indi, cluster) %>%
    left_join(cluster_summary_unique, by = "cluster")
  
  # 🔹 Build filename with timestamp
  fn <- paste0(outdir, "/FinalTable_",
               exp_flag, "_dataset", dataset_id, "_",
               format(Sys.Date(), "%d_%B_%Y"), "_",
               format(Sys.time(), "%H_%M_%OS3"), ".csv")
  
  # 🔹 Save to CSV
  write.csv(output_table, fn, row.names = FALSE)
  
  message("✅ Final table written to: ", fn)
  return(output_table)
}


#generate_final_table <- function(scores, row_clusters, cluster_summary) {
#  scores$cluster <- as.character(row_clusters)
#  output_table <- scores %>%
#    select(indi, cluster) %>%
#    left_join(cluster_summary, by = "cluster")
#  return(output_table)
#}
