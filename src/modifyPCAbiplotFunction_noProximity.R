setwd("~/deconvolve_github_persicomaria/FULL/codechuncks/")


load("./DataRR/newSmatrix18Sept2025YesFilterForLowCurrencyMetabNoDupl.rda")
#load("/home/maria/deconvolve_github_persicomaria/SMATpipeline/DataRR/newSmatrix18Sept2025YesFilterForLowCurrencyMetabNoDupl.rda")
dim(SMAT2025lowCurrencyMetabFilteredOut.nodupl)
# [1] 4195  320
range(SMAT2025lowCurrencyMetabFilteredOut.nodupl)
Smat <- SMAT2025lowCurrencyMetabFilteredOut.nodupl#

source("./scripts/d0_Sept9-25deriveDvectors_WirbelCohort.R")
# now we have df (data frame of d vectors)
head(d.vec.ref_start_WvecRescaled)

df<-d.vec.ref_start_WvecRescaled
dim(df)

dvec_mat<-t(df)
dim(dvec_mat) #rows indi , cols metabolites

source("~/deconvolve_github_persicomaria/FULL/codechuncks/src/filt_by_variance.R")
thresholds <- c(10,100,200, 500,1000,1500,2000,2500)

filtered_list <- list()

for (thr in thresholds) {
  filtered_list[[as.character(thr)]] <- list()
  
  filtered_mat <- filter_modules_by_variance(dvec_mat, threshold = thr)
  
  filtered_list[[as.character(thr)]] <- filtered_mat
  
  cat("Threshold:", thr,
      "-> Dimensions:", dim(filtered_mat)[1], "x", dim(filtered_mat)[2], "\n")
}

##
source("~/deconvolve_github_persicomaria/FULL/codechuncks/src/1_ldgsFgv5.R")
library(ggplot2)
library(ggrepel)
library(dplyr)
library(tibble)
library(gridExtra)
library(grid)
library(cowplot)

pcRange<-1:2
#mat<-filtered_list[["10"]]
exp_flag<-"pca_on_dstartdref_biplot_LdgsAsGTnull"
save_pdf=FALSE
dataset_id="prmtScores"
# --- PCA + biplot ---

filtered_list[["10"]][1:5,1:5]
#      C00012   C00014    C00016   C00018    C00019
#hea1 157.11397 4204.396 -233.8966 177.8300 -4009.157
#hea2  25.06233 2529.449 -103.9555 366.8415 -3665.388
#hea3  19.31183 2557.527 -119.0078 277.2680 -3247.633
#hea4  22.71640 3154.265 -118.9598 102.1151 -2426.137
#hea5 109.22161 3703.844 -218.7620 188.7668 -3929.148

load("./DataRR/CHEMnamsKEGGCMPDwithGlycansWithInv.rda")
chemNamesFromLiterature=CHEMnamsKEGGCMPD[c("C05357","C05358","C03680","C00681")]
#C05357                           C05358
#"Oxidized azurin"                 "Reduced azurin"
#C03680                           C00681
#"4-Imidazolone-5-propanoate" "1-Acyl-sn-glycerol 3-phosphate"
annotations <- c("C05357" = "Oxidized azurin",
                 "C05358" = "Reduced azurin",
                 "C03680" = "4-Imidazolone-5-propanoate",
                 "C00681" = "1-Acyl-sn-glycerol 3-phosphate")
pca_out <-pca_biplot_with_table(filtered_list[["10"]],
                                pcRange = pcRange,
                                arrow_scale_param=3150,
                                ldgsForeground=NULL,#c("C05357","C05358","C03680","C00681"),
                                ldgsAnnotations =NULL,# annotations,
                                exp_flag = exp_flag,
                                save_pdf = save_pdf,
                                dataset_id = dataset_id ,
                                criterion = "magnitude",   # "magnitude", "contrib", or "quality"
                                top_n = 3,                 # number of loadings to highlight
                                show_chemNams = NULL )      # named vector: names = KEGG IDs, values = chemical names)
str(pca_out)

plot(pca_out$plot)
save(pca_out,file = "~/deconvolve_github_persicomaria/FULL/codechuncks/pca_out_Thurs4Dec2025.rda")

## final aim display hea and CRC with different colors with lds as choice among 4+1 ? 
# which is the difference with haveFun*: there is no the clustering on the proximity matrix; 
# Scores 
PCX_name<-"PC1"
PCY_name<-"PC2"

my.temp.df<-as.data.frame(pca_out$prcomp$x)%>%
  tibble::rownames_to_column("indi") %>%
  mutate(
    PCX_val = .data[[PCX_name]],
    PCY_val = .data[[PCY_name]]
  )

View(my.temp.df)

idx.hea<-grep("hea",my.temp.df$indi)
ifelse(grepl("^hea",my.temp.df$indi),"H","CRC")
scores <- as.data.frame(pr$x) %>%
  tibble::rownames_to_column("indi") %>%
  mutate(
    PCX_val = .data[[PCX_name]],
    PCY_val = .data[[PCY_name]]
  )
