setwd("~/deconvolve_github_persicomaria/FULL/codechuncks/")
#source("./src/get_centroids.R")
source("./src/pairing_by_centroids.R")
# it contains : (WvectorsCollectorDF,WvectorsCollectorDF_rescaled,d.vec.references_WvecRescaled)

head(d.vec.references_WvecRescaled)

df<-d.vec.references_WvecRescaled

set.seed(123)

# Simulate toy data
#set.seed(1)
#df <- as.data.frame(matrix(rnorm(50 * 54), nrow = 50))
#colnames(df)[1:32] <- paste0("healthy_", 1:32)
#colnames(df)[33:54] <- paste0("pat_", 1:22)

# Use the function
#pairs <- get_dVec_centroids(df, clusteringMethod = "kmeans", distanceMetric = "cosine_distance", k = 5)
#print(pairs)
# Run pairing
result <- get_dVec_centroids(
  df,
  groupX_index = 1:32,
  groupY_index = 33:54,
  clusteringMethod = "kmeans",
  distanceMetric = "cosine_distance",
  k = 5
)

# Output pairing
#print(result$pair_indices)

# Cluster assignments of patients
print(result$cluster_labels)
