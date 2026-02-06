setwd("/home/maria/deconvolve_github_persicomaria/FULL/codechuncks/")

# Load required libraries
library(tidyverse)
library(cluster)
library(factoextra)
library(rpart)
library(rpart.plot)
library(arules)
library(arulesViz)
library(caret)
library(data.table)

# STEP 0 preparing clean input dir
load("./DataRR/indiStringPairs.rda")

prepareTrajectoryInputData <- function(
    indiStringPairs,
    sourceDir = "./test_cohortLevel_trajectoryAnalysis",
    targetDir = "./inputDataForTrajectoryAnalysis",
    verbose = TRUE
) {
  
  if (missing(indiStringPairs) || length(indiStringPairs) == 0) {
    stop("indiStringPairs must be provided and non-empty.")
  }
  
  if (!dir.exists(sourceDir)) {
    stop("Source directory does not exist: ", sourceDir)
  }
  
  if (!dir.exists(targetDir)) {
    dir.create(targetDir, recursive = TRUE)
  }
  
  # List all csv files
  files <- list.files(sourceDir, pattern = "\\.csv$", full.names = TRUE)
  
  if (length(files) == 0) {
    warning("No CSV files found in source directory.")
    return(invisible(NULL))
  }
  
  keptPairs <- character(0)
  
  for (id in indiStringPairs) {
    
    # Find bacteria file (old or new naming)
    bacteriaFile <- files[
      grepl(id, files) &
        (
          grepl("relAbu_distanceSummary_allPairs", files) |
            grepl(paste0("^", id, "_bacteria\\.csv$"), basename(files))
        )
    ]
    
    # Find metabolites file (old or new naming)
    metabolitesFile <- files[
      grepl(id, files) &
        (
          grepl("rawScore_distanceSummary_allPairs", files) |
            grepl(paste0("^", id, "_metabolites\\.csv$"), basename(files))
        )
    ]
    
    if (length(bacteriaFile) >= 1 && length(metabolitesFile) >= 1) {
      
      bacteriaFile <- bacteriaFile[1]
      metabolitesFile <- metabolitesFile[1]
      
      file.copy(
        from = bacteriaFile,
        to = file.path(targetDir, paste0(id, "_bacteria.csv")),
        overwrite = TRUE
      )
      
      file.copy(
        from = metabolitesFile,
        to = file.path(targetDir, paste0(id, "_metabolites.csv")),
        overwrite = TRUE
      )
      
      keptPairs <- c(keptPairs, id)
      
      if (verbose) {
        message("✓ Validated & kept: ", id)
      }
      
    } else {
      
      if (verbose) {
        missingPart <- c()
        if (length(bacteriaFile) == 0) missingPart <- c(missingPart, "bacteria")
        if (length(metabolitesFile) == 0) missingPart <- c(missingPart, "metabolites")
        
        message(
          "✗ Discarded ", id, 
          " (missing: ", paste(missingPart, collapse = ", "), ")"
        )
      }
    }
  }
  
  if (verbose) {
    message("----")
    message(
      "Total validated pairs kept: ",
      length(keptPairs), " / ", length(indiStringPairs)
    )
  }
  
  invisible(keptPairs)
}
kept <- prepareTrajectoryInputData(
  indiStringPairs = indiStringPairs,
  verbose = TRUE
)


# ============================================================================
# STEP 1: DATA LOADING AND AGGREGATION
# ============================================================================

# Function to load and process individual patient data
load_patient_data <- function(patient_id, data_dir) {
  
  # Load metabolite data
  metabolite_file <- file.path(data_dir, paste0(patient_id, "_metabolites.csv"))
  bacteria_file <- file.path(data_dir, paste0(patient_id, "_bacteria.csv"))
  
  if (!file.exists(metabolite_file) | !file.exists(bacteria_file)) {
    return(NULL)
  }
  
  metabolite_df <- read.csv(metabolite_file)
  bacteria_df <- read.csv(bacteria_file)
  
  # Extract trajectory features for this patient
  patient_features <- list(
    patient_id = patient_id,
    
    # Metabolite trajectory summaries
    mean_dist_dref_dhat = mean(metabolite_df$distance_dref_dhat, na.rm = TRUE),
    median_dist_dref_dhat = median(metabolite_df$distance_dref_dhat, na.rm = TRUE),
    sd_dist_dref_dhat = sd(metabolite_df$distance_dref_dhat, na.rm = TRUE),
    max_dist_dref_dhat = max(metabolite_df$distance_dref_dhat, na.rm = TRUE),
    
    mean_dist_dref_dstart = mean(metabolite_df$distance_dref_dstart, na.rm = TRUE),
    median_dist_dref_dstart = median(metabolite_df$distance_dref_dstart, na.rm = TRUE),
    
    mean_dist_dstart_dhat = mean(metabolite_df$distance_dstart_dhat, na.rm = TRUE),
    median_dist_dstart_dhat = median(metabolite_df$distance_dstart_dhat, na.rm = TRUE),
    
    # Bacterial trajectory summaries
    mean_dist_what_wstart = mean(bacteria_df$distance_what_wstart, na.rm = TRUE),
    median_dist_what_wstart = median(bacteria_df$distance_what_wstart, na.rm = TRUE),
    sd_dist_what_wstart = sd(bacteria_df$distance_what_wstart, na.rm = TRUE),
    
    mean_dist_what_wref = mean(bacteria_df$distance_what_wref, na.rm = TRUE),
    median_dist_what_wref = median(bacteria_df$distance_what_wref, na.rm = TRUE),
    
    mean_dist_wref_wstart = mean(bacteria_df$distance_wref_wstart, na.rm = TRUE),
    median_dist_wref_wstart = median(bacteria_df$distance_wref_wstart, na.rm = TRUE),
    
    # Trajectory efficiency metrics
    metabolite_improvement = mean(metabolite_df$distance_dref_dstart - 
                                   metabolite_df$distance_dref_dhat, na.rm = TRUE),
    metabolite_trajectory_ratio = mean(metabolite_df$distance_dstart_dhat / 
                                       (metabolite_df$distance_dref_dstart + 1), na.rm = TRUE),
    
    bacterial_change_magnitude = mean(bacteria_df$distance_what_wstart, na.rm = TRUE),
    
    # Number of metabolites/bacteria analyzed
    n_metabolites = nrow(metabolite_df),
    n_bacteria = sum(!is.na(bacteria_df$distance_what_wstart))
  )
  
  return(as.data.frame(patient_features))
}

# Load all patient data
load_cohort_data <- function(data_dir, pattern = "_metabolites.csv") {
  # Get all patient IDs
  metabolite_files <- list.files(data_dir, pattern = pattern, full.names = FALSE)
  patient_ids <- gsub(pattern, "", metabolite_files)
  
  # Load data for all patients
  cohort_list <- lapply(patient_ids, function(id) {
    load_patient_data(id, data_dir)
  })
  
  # Combine into single data frame
  cohort_df <- bind_rows(cohort_list)
  return(cohort_df)
}

# Example usage:
data_dir_distanceVectors<-"./inputDataForTrajectoryAnalysis/"
cohort_data <- load_cohort_data(data_dir_distanceVectors)

# ============================================================================
# STEP 2: CLUSTERING ANALYSIS - Find Trajectory Patterns
# ============================================================================

perform_trajectory_clustering <- function(cohort_df, n_clusters = 4) {
 #@
  #cohort_df<-cohort_data
  # Select features for clustering (6 core distance metrics)
  clustering_features <- cohort_df %>%
    select(mean_dist_dref_dhat, mean_dist_dref_dstart, mean_dist_dstart_dhat,
           mean_dist_what_wstart, mean_dist_what_wref, mean_dist_wref_wstart) %>%
    na.omit()
  
  # Store patient IDs for later
  patient_ids <- cohort_df$patient_id[complete.cases(clustering_features)]
  
  # Standardize features
  clustering_features_scaled <- scale(clustering_features)
  
  # Determine optimal number of clusters (Elbow method)
  set.seed(123)
  fviz_nbclust(clustering_features_scaled, kmeans, method = "wss") +
    ggtitle("Elbow Method for Optimal k")
  
  # Perform K-means clustering
  set.seed(123)
  kmeans_result <- kmeans(clustering_features_scaled, centers = n_clusters, nstart = 25)
  
  # Add cluster assignments to original data
  cohort_df_clustered <- cohort_df %>%
    mutate(cluster = NA)
  
  cohort_df_clustered$cluster[complete.cases(clustering_features)] <- kmeans_result$cluster
  
  # Visualize clusters (PCA projection)
  p1 <- fviz_cluster(kmeans_result, data = clustering_features_scaled,
                     geom = "point",
                     ellipse.type = "convex",
                     ggtheme = theme_bw()) +
    ggtitle("Patient Trajectory Clusters (PCA projection)")
  
  print(p1)
  
  return(list(
    cohort_data = cohort_df_clustered,
    kmeans_result = kmeans_result,
    scaled_features = clustering_features_scaled,
    feature_names = colnames(clustering_features)
  ))
}

# ============================================================================
# STEP 3: DECISION TREE - Extract Interpretable Rules
# ============================================================================

build_trajectory_rules <- function(clustering_result) {
  
  cohort_df <- clustering_result$cohort_data
  
  # Prepare data for decision tree
  tree_data <- cohort_df %>%
    filter(!is.na(cluster)) %>%
    select(cluster, mean_dist_dref_dhat, mean_dist_dref_dstart, mean_dist_dstart_dhat,
           mean_dist_what_wstart, mean_dist_what_wref, mean_dist_wref_wstart,
           metabolite_improvement, metabolite_trajectory_ratio, bacterial_change_magnitude)
  
  tree_data$cluster <- as.factor(tree_data$cluster)
  
  # Build decision tree
  set.seed(123)
  tree_model <- rpart(cluster ~ ., 
                      data = tree_data,
                      method = "class",
                      control = rpart.control(
                        minsplit = 10,
                        minbucket = 5,
                        cp = 0.01,
                        maxdepth = 5
                      ))
  
  # Plot the tree
  rpart.plot(tree_model, 
             type = 4, 
             extra = 104,
             under = TRUE,
             cex = 0.8,
             main = "Decision Tree: Trajectory Pattern Rules")
  
  # Print rules in text format
  cat("\n=== TRAJECTORY CLASSIFICATION RULES ===\n\n")
  print(tree_model)
  
  # Extract rules as data frame
  rules_df <- as.data.frame(rpart.rules(tree_model, style = "wide"))
  
  # Calculate variable importance
  var_importance <- tree_model$variable.importance
  var_importance_df <- data.frame(
    variable = names(var_importance),
    importance = var_importance
  ) %>%
    arrange(desc(importance))
  
  cat("\n=== VARIABLE IMPORTANCE ===\n")
  print(var_importance_df)
  
  return(list(
    tree_model = tree_model,
    rules = rules_df,
    variable_importance = var_importance_df
  ))
}

# ============================================================================
# STEP 4: CLUSTER CHARACTERIZATION
# ============================================================================

characterize_clusters <- function(clustering_result) {
  
  cohort_df <- clustering_result$cohort_data
  
  # Summary statistics by cluster
  cluster_summary <- cohort_df %>%
    filter(!is.na(cluster)) %>%
    group_by(cluster) %>%
    summarise(
      n_patients = n(),
      
      # Metabolite distances
      mean_dref_dhat = mean(mean_dist_dref_dhat, na.rm = TRUE),
      sd_dref_dhat = sd(mean_dist_dref_dhat, na.rm = TRUE),
      
      mean_dref_dstart = mean(mean_dist_dref_dstart, na.rm = TRUE),
      mean_dstart_dhat = mean(mean_dist_dstart_dhat, na.rm = TRUE),
      
      # Bacterial distances
      mean_what_wstart = mean(mean_dist_what_wstart, na.rm = TRUE),
      mean_what_wref = mean(mean_dist_what_wref, na.rm = TRUE),
      mean_wref_wstart = mean(mean_dist_wref_wstart, na.rm = TRUE),
      
      # Trajectory metrics
      mean_improvement = mean(metabolite_improvement, na.rm = TRUE),
      mean_trajectory_ratio = mean(metabolite_trajectory_ratio, na.rm = TRUE)
    )
  
  print(cluster_summary)
  
  # Visualize cluster characteristics
  cluster_long <- cohort_df %>%
    filter(!is.na(cluster)) %>%
    select(cluster, mean_dist_dref_dhat, mean_dist_dref_dstart, mean_dist_dstart_dhat,
           mean_dist_what_wstart, mean_dist_what_wref, mean_dist_wref_wstart) %>%
    pivot_longer(cols = -cluster, names_to = "metric", values_to = "value")
  
  p <- ggplot(cluster_long, aes(x = as.factor(cluster), y = value, fill = as.factor(cluster))) +
    geom_boxplot() +
    facet_wrap(~metric, scales = "free_y", ncol = 2) +
    theme_bw() +
    labs(title = "Trajectory Metrics by Cluster",
         x = "Cluster",
         y = "Distance Value",
         fill = "Cluster") +
    theme(legend.position = "bottom")
  
  print(p)
  
  return(cluster_summary)
}

# ============================================================================
# STEP 5: ASSOCIATION RULE MINING (Alternative Approach)
# ============================================================================

mine_trajectory_rules <- function(cohort_df, support = 0.1, confidence = 0.6) {
  
  # Discretize continuous variables for association rule mining
  discretize_data <- cohort_df %>%
    filter(!is.na(mean_dist_dref_dhat)) %>%
    mutate(
      dref_dhat_cat = cut(mean_dist_dref_dhat, 
                          breaks = quantile(mean_dist_dref_dhat, probs = seq(0, 1, 0.33), na.rm = TRUE),
                          labels = c("low", "medium", "high"),
                          include.lowest = TRUE),
      
      dref_dstart_cat = cut(mean_dist_dref_dstart,
                            breaks = quantile(mean_dist_dref_dstart, probs = seq(0, 1, 0.33), na.rm = TRUE),
                            labels = c("low", "medium", "high"),
                            include.lowest = TRUE),
      
      dstart_dhat_cat = cut(mean_dist_dstart_dhat,
                            breaks = quantile(mean_dist_dstart_dhat, probs = seq(0, 1, 0.33), na.rm = TRUE),
                            labels = c("low", "medium", "high"),
                            include.lowest = TRUE),
      
      what_wstart_cat = cut(mean_dist_what_wstart,
                            breaks = quantile(mean_dist_what_wstart, probs = seq(0, 1, 0.33), na.rm = TRUE),
                            labels = c("low", "medium", "high"),
                            include.lowest = TRUE),
      
      improvement_cat = cut(metabolite_improvement,
                            breaks = c(-Inf, 0, Inf),
                            labels = c("worsened", "improved"))
    ) %>%
    select(ends_with("_cat"))
  
  # Convert to transactions
  transactions <- as(discretize_data, "transactions")
  
  # Mine association rules
  rules <- apriori(transactions,
                   parameter = list(support = support, 
                                   confidence = confidence,
                                   minlen = 2))
  
  # Sort by lift
  rules_sorted <- sort(rules, by = "lift", decreasing = TRUE)
  
  # Display top rules
  cat("\n=== TOP ASSOCIATION RULES ===\n")
  inspect(head(rules_sorted, 10))
  
  # Visualize rules
  if (length(rules_sorted) > 0) {
    plot(rules_sorted, method = "graph", engine = "htmlwidget")
  }
  
  return(rules_sorted)
}

# ============================================================================
# STEP 6: MAIN ANALYSIS PIPELINE
# ============================================================================

run_complete_analysis <- function(data_dir, n_clusters = 4) {
  
  cat("=== LOADING COHORT DATA ===\n")
  cohort_data <- load_cohort_data(data_dir_distanceVectors)
  cat(sprintf("Loaded data for %d patients\n\n", nrow(cohort_data)))
  #n_clusters =2
  cat("=== PERFORMING CLUSTERING ===\n")
  clustering_result <- perform_trajectory_clustering(cohort_data, n_clusters)
  cat("\n")
  
  cat("=== EXTRACTING DECISION TREE RULES ===\n")
  tree_rules <- build_trajectory_rules(clustering_result)
  cat("\n")
  
  cat("=== CHARACTERIZING CLUSTERS ===\n")
  cluster_chars <- characterize_clusters(clustering_result)
  cat("\n")
  
  cat("=== MINING ASSOCIATION RULES ===\n")
  assoc_rules <- mine_trajectory_rules(cohort_data)
  
  return(list(
    cohort_data = cohort_data,
    clustering = clustering_result,
    tree_rules = tree_rules,
    cluster_characteristics = cluster_chars,
    association_rules = assoc_rules
  ))
}

# ============================================================================
# EXAMPLE USAGE
# ============================================================================

# Run the complete analysis
results <- run_complete_analysis("./inputDataForTrajectoryAnalysis/", n_clusters = 4)

# Access specific results:
 results$cohort_data           # Full cohort data with cluster assignments
results$clustering            # Clustering results
results$tree_rules            # Decision tree and rules
# results$cluster_characteristics # Cluster summaries
# results$association_rules     # Association rules

# Export results
write.csv(results$cohort_data, "cohort_trajectory_patterns.csv", row.names = FALSE)
write.csv(results$tree_rules$variable_importance, "feature_importance.csv", row.names = FALSE)
write.csv(assoc_rules, "assoc_rules.csv", row.names = FALSE)

# https://chatgpt.com/c/6972671f-9248-8327-ba2f-978ad63fc4f1
source("./src/build_trajectory_input.R")
trajectory_table <- build_trajectory_input()
dim(trajectory_table)
head(trajectory_table[,c(1,10:12)])
tail(trajectory_table)
colnames(trajectory_table)
#[1] "individual_id"                           "bacteria"                               
#[3] "distance_what_wstart"                    "distance_what_wref"                     
#[5] "distance_wref_wstart"                    "subgroup"                               
#[7] "wRef"                                    "wStart"                                 
#[9] "wHat"                                    "distance_dref_dhat_D-Galactose_C00124"  
#[11] "distance_dref_dstart_D-Galactose_C00124" "distance_dstart_dhat_D-Galactose_C00124"

table(trajectory_table$individual_id)[1:5]

