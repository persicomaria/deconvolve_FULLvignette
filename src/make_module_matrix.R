# usage
#options(warn = -1)
#setwd("/home/maria/deconvolve_github_persicomaria/FULL/codechuncks")
#library(ggplot2)
#library(ggrepel)
#suppressPackageStartupMessages(library(dplyr))
#library(tibble)
#suppressPackageStartupMessages(library(gridExtra))
#library(grid)
#suppressPackageStartupMessages(library(ComplexHeatmap))
#suppressPackageStartupMessages(library(circlize))

#modules.df<-read.csv("module.csv",header=F,sep="\t")
#head(modules.df)
#ModulesSet<-modules.df$V1

#all_modules<-ModulesSet
#final_matrix <- make_module_matrix(result, all_modules)
#head(final_matrix)
make_module_matrix <- function(result, all_modules) {
  
  # flatten nested structure
  flat <- list()
  for (ele in names(result)) {
    for (b in names(result[[ele]])) {
      cname <- paste(ele, b, sep = "_")
      flat[[cname]] <- result[[ele]][[b]]
    }
  }
  
  # align each vector to the full module universe
  flat_aligned <- lapply(flat, function(v) {
    out <- numeric(length(all_modules))
    names(out) <- all_modules
    # only fill values for modules that exist
    out[names(v)] <- v
    out
  })
  
  # bind columns
  mat <- do.call(cbind, flat_aligned)
  
  rownames(mat) <- all_modules
  return(mat)
}

#mat_nozero_case_0Pos <- final_matrix[rowSums(final_matrix) != 0, ]
#dim(mat_nozero_case_0Pos)

#mat_nozero_case_0Pos.2 <- mat_nozero_case_0Pos[,colSums(mat_nozero_case_0Pos) != 0 ]
#dim(mat_nozero_case_0Pos.2)

#head(mat_nozero_case_0Pos.2)
