#input d.vec.references_WvecRescaled
#output result$cluster_labels, result$pair_indices, names(result$pair_indices),as.vector(result$pair_indices),result$centroids
#
# function to be sourced: pairing_by_centroids.R

#example of how to inspect output 
#head(result$centroids[1:5,1:16])
# str(result)
#List of 3
#$ pair_indices  : Named int [1:32] 41 48 42 44 45 49 49 33 34 35 ...
#..- attr(*, "names")= chr [1:32] "hea1" "hea2" "hea3" "hea4" ...
#$ cluster_labels: Named int [1:22] 4 4 4 4 2 5 1 4 1 1 ...
#..- attr(*, "names")= chr [1:22] "pat1" "pat2" "pat3" "pat4" ...
#$ centroids     : num [1:5, 1:3578] 0 0 0 0 0 ...
#..- attr(*, "dimnames")=List of 2
#.. ..$ : chr [1:5] "1" "2" "3" "4" ...
#.. ..$ : chr [1:3578] "C00469" "C00084" "C00473" "C00376" ...
# length(result$cluster_labels)
#[1] 22
# length(result$pair_indices)
#[1] 32
 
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
