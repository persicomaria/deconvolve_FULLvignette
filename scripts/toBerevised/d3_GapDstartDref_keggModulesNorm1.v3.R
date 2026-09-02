setwd("/home/maria/deconvolve_github_persicomaria/FULL/codechuncks/results_reverseB_xtrs33_SmatRelease28July2025/")
load(".RData")
install.packages("ragg")
library(factoextra)
library("FactoMineR")

#install.packages("Cairo", type = "source")
#install.packages("svglite")

#options(bitmapType='cairo')
#library(Cairo)

#plot(pca_gapMatrix_SmatRelease20July2025_diffVecSum)

find_value <- function(m, val, tol = 1e-4) {
  # Flatten matrix
  vec <- as.vector(m)
  
  # Find closest index
  idx <- which.min(abs(vec - val))
  
  # Check if it's within tolerance
  if (abs(vec[idx] - val) > tol) {
    warning("No value found within tolerance")
    return(NULL)
  }
  
  # Map back to row/col
  coords <- arrayInd(idx, dim(m))
  
  list(
    row = rownames(m)[coords[1]],
    col = colnames(m)[coords[2]],
    value = m[coords[1], coords[2]],
    index = idx
  )
}

library(stringr)


files_toload<-dir("~/deconvolve_github_persicomaria/FULL/codechuncks/results_reverseB_xtrs33_SmatRelease28July2025")
files_toload_full<-dir("~/deconvolve_github_persicomaria/FULL/codechuncks/results_reverseB_xtrs33_SmatRelease28July2025",
                       , pattern="WvecRescaled", full.names = T
)
grep("^dcv" ,files_toload)
grep("dcvltn_WvecRescaled_SmatJuly2025_hea1_pat1",files_toload)

nams<-stringr::str_split_fixed((stringr::str_split_fixed(files_toload[grep("^dcv" ,files_toload)],"\\.",2)[,1]),"_",4)[,4]

gap_dRef_dStart_matrix_SmatRelease20July2025<-matrix(NA, nrow=length(nams), ncol=length(names(keggModuleDataListOf3Slots[[1]])),dimnames = list(nams,names(keggModuleDataListOf3Slots[[1]])))
rownames(gap_dRef_dStart_matrix_SmatRelease20July2025)<-nams
colnames(gap_dRef_dStart_matrix_SmatRelease20July2025)<-names(keggModuleDataListOf3Slots[[1]])

head(gap_dRef_dStart_matrix_SmatRelease20July2025)
View(gap_dRef_dStart_matrix_SmatRelease20July2025)

files_toload_full_ss <-files_toload_full[grep("dcvltn" ,files_toload_full)]

for (i in nams)#files_toload
{
  #i="hea1_pat19"
  cat(i,"\n")
  #tmp<-stringr::str_split_fixed(files_toload[i],"_|\\.",5)[,c(3:4)]
  #tmp<-stringr::str_split_fixed(files_toload[i],"_|\\.",5)[,c(4:5)]
  #load(files_toload_full[i])
  #cat(paste0("processing ",tmp, "..."),"\n")
  #gap_dRef_dStart_matrix[tmp[1],tmp[2]]<-result$predErr
  #tmpIndi1<-tmp[1]#strsplit(tmp[2],"_",1)[[1]][1]
  #tmpIndi2<-strsplit(tmp[2],".",1)[[1]][1]
  
  #idx=grep(i,files_toload_full[grep("^dcv" ,files_toload_full)]
  
  
  idx=grep(paste(i,"\\.",sep=""),files_toload_full_ss)
  
  load(files_toload_full_ss[idx])
  #str(result)
  # # gap_dRef_dStart_matrix[i]<-norm(result$dRef - result$dStart,"F")
  for(j in names(keggModuleDataListOf3Slots[[1]])){
    cmpds.sel<-keggModuleDataListOf3Slots[[1]][[j]]
    incommoncpd.ref=intersect(cmpds.sel, rownames(result$dRef))
    incommoncpd.start=intersect(cmpds.sel, names(result$dStart))
    cat("how many cmpds in common start community and in module ",j,"? ",length(incommoncpd.start),"\n")
    cat("how many cmpds in common ref community and in module ",j,"? ",length(incommoncpd.ref),"\n")
    union.common=union(incommoncpd.ref,incommoncpd.start)
    
    gap_dref_dstart_norm2<-norm(as.matrix(result$dRef[union.common,] - result$dStart[union.common]),"F")
    
    cat(gap_dref_dstart_norm2,"\n")
    
    gap_dRef_dStart_matrix_SmatRelease20July2025[i,j]<-gap_dref_dstart_norm2
    
  }
  
  #rm(result)
}

head(sort(as.vector(gap_dRef_dStart_matrix_SmatRelease20July2025),decreasing=T),20)

col.collector=c()
row.collector=c()

for(val in head(sort(as.vector(gap_dRef_dStart_matrix_SmatRelease20July2025),decreasing=T),200)){
  res.find.col=find_value(gap_dRef_dStart_matrix_SmatRelease20July2025, val)$col
  res.find.row=find_value(gap_dRef_dStart_matrix_SmatRelease20July2025, val)$row
  cat(res.find.col,"\n")
  cat(res.find.row,"\n")
  
  col.collector=c(col.collector,res.find.col)
  row.collector=c(row.collector,res.find.row)
  
}

ModulesHighestGaps<-unique(col.collector)
indiPairsAssociatedWithModulesHighestGaps<-unique(row.collector)

#rownames( keggModuleDataListOf3Slots[[2]])<-keggModuleDataListOf3Slots[[2]]$keggModulID



GapsInKEGGmodules_SmatRelease20July2025_Dref_Dstart<-keggModuleDataListOf3Slots[[2]][ModulesHighestGaps,]

######################### sum of diff vector  instead norm2 #############################################

for (i in nams)#files_toload
{
  #i="hea1_pat19"
  cat(i,"\n")
  #tmp<-stringr::str_split_fixed(files_toload[i],"_|\\.",5)[,c(3:4)]
  #tmp<-stringr::str_split_fixed(files_toload[i],"_|\\.",5)[,c(4:5)]
  #load(files_toload_full[i])
  #cat(paste0("processing ",tmp, "..."),"\n")
  #gap_dRef_dStart_matrix[tmp[1],tmp[2]]<-result$predErr
  #tmpIndi1<-tmp[1]#strsplit(tmp[2],"_",1)[[1]][1]
  #tmpIndi2<-strsplit(tmp[2],".",1)[[1]][1]
  
  #idx=grep(i,files_toload_full[grep("^dcv" ,files_toload_full)]
  
  
  idx=grep(paste(i,"\\.",sep=""),files_toload_full_ss)
  
  load(files_toload_full_ss[idx])
  #str(result)
  # # gap_dRef_dStart_matrix[i]<-norm(result$dRef - result$dStart,"F")
  for(j in names(keggModuleDataListOf3Slots[[1]])){
    cmpds.sel<-keggModuleDataListOf3Slots[[1]][[j]]
    incommoncpd.ref=intersect(cmpds.sel, rownames(result$dRef))
    incommoncpd.start=intersect(cmpds.sel, names(result$dStart))
    cat("how many cmpds in common start community and in module ",j,"? ",length(incommoncpd.start),"\n")
    cat("how many cmpds in common ref community and in module ",j,"? ",length(incommoncpd.ref),"\n")
    union.common=union(incommoncpd.ref,incommoncpd.start)
    
    gap_dref_dstart_norm2<-sum(as.matrix(result$dRef[union.common,] - result$dStart[union.common]))
    
    cat(gap_dref_dstart_norm2,"\n")
    
    gap_dRef_dStart_matrix_SmatRelease20July2025[i,j]<-gap_dref_dstart_norm2
    
  }
  
  #rm(result)
}
gap_dRef_dStart_matrix_SmatRelease20July2025_diffVecSum<-gap_dRef_dStart_matrix_SmatRelease20July2025
dim(gap_dRef_dStart_matrix_SmatRelease20July2025_diffVecSum)

pca_gapMatrix_SmatRelease20July2025_diffVecSum <- prcomp(gap_dRef_dStart_matrix_SmatRelease20July2025_diffVecSum, scale. = FALSE)
head(rownames(pca_gapMatrix_SmatRelease20July2025_diffVecSum$x))

idx.healthy<-grep("^hea",rownames(pca_gapMatrix_SmatRelease20July2025_diffVecSum$x))

pdf("myDay4Test.pdf")
fviz_pca_var(pca_gapMatrix_SmatRelease20July2025_diffVecSum, col.var = "black")
dev.off()

pdf("myDay4TestBis.pdf")
plot(pca_gapMatrix_SmatRelease20July2025_diffVecSum)
dev.off()

pdf("myDay4TestTris.pdf")

pca_bis<-PCA(gap_dRef_dStart_matrix_SmatRelease20July2025_diffVecSum[idx.healthy,], scale.unit=FALSE)

plot(pca_bis)

dev.off()


############### reducing the modules by grabbing just the top N

head(sort(as.vector(gap_dRef_dStart_matrix_SmatRelease20July2025_diffVecSum),decreasing=T),200)
length(as.vector(gap_dRef_dStart_matrix_SmatRelease20July2025_diffVecSum))
col.collector=c()
row.collector=c()

for(val in head(sort(as.vector(gap_dRef_dStart_matrix_SmatRelease20July2025_diffVecSum),decreasing=T),100000)){
  res.find.col=find_value(gap_dRef_dStart_matrix_SmatRelease20July2025_diffVecSum, val)$col
  res.find.row=find_value(gap_dRef_dStart_matrix_SmatRelease20July2025_diffVecSum, val)$row
  cat(res.find.col,"\n")
  cat(res.find.row,"\n")
  
  col.collector=c(col.collector,res.find.col)
  row.collector=c(row.collector,res.find.row)
  
}

ModulesHighestGaps<-unique(col.collector)
indiPairsAssociatedWithModulesHighestGaps<-unique(row.collector)
length(ModulesHighestGaps)
length(indiPairsAssociatedWithModulesHighestGaps)
idx.hea.associatedHighGapModules=grep("^hea",indiPairsAssociatedWithModulesHighestGaps)
length(idx.hea.associatedHighGapModules)
indiSel=indiPairsAssociatedWithModulesHighestGaps[idx.hea.associatedHighGapModules]

pdf("PCA_gap_dRef_dStart_matrix.pdf",width = 16, height = 28)

pca_bis<-PCA(gap_dRef_dStart_matrix_SmatRelease20July2025_diffVecSum[indiSel,ModulesHighestGaps], scale.unit=FALSE)

plot(pca_bis,labelsize=1.5,repel=T)

dev.off()



pdf("PCAind_gap_dRef_dStart_matrix.pdf")
fviz_pca_ind(pca_bis,labelsize=1.5,repel=T)# ,col.ind = grps
dev.off()

#rownames( keggModuleDataListOf3Slots[[2]])<-keggModuleDataListOf3Slots[[2]]$keggModulID



GapsInKEGGmodules_SummOfDiffVec_SmatRelease20July2025_Dref_Dstart<-keggModuleDataListOf3Slots[[2]][ModulesHighestGaps,]
dim(GapsInKEGGmodules_SummOfDiffVec_SmatRelease20July2025_Dref_Dstart)
#############################################################################################################################
######################## comparison with old release Smat 2023 ###############################################################
##############################################################################################################################
#setwd("/media/maria/T7/dcvltn_results_SmatRelease2023/results_reverseB_xtrs33")

#files_toload<-dir("/media/maria/T7/dcvltn_results_SmatRelease2023/results_reverseB_xtrs33")
#files_toload_full<-dir("/media/maria/T7/dcvltn_results_SmatRelease2023/results_reverseB_xtrs33",
                       #, pattern="WvecRescaled", full.names = T
#)
files_toload<-dir("~/deconvolve_github_persicomaria/FULL/codechuncks/dcvltn_results_SmatRelease2023")
files_toload_full<-dir("~/deconvolve_github_persicomaria/FULL/codechuncks/dcvltn_results_SmatRelease2023",
                       , pattern="WvecRescaled", full.names = T
)
grep("^dcv" ,files_toload)

nams<-stringr::str_split_fixed((stringr::str_split_fixed(files_toload[grep("^dcv" ,files_toload)],"\\.",2)[,1]),"_",3)[,3]
#stringr::str_split_fixed((stringr::str_split_fixed(files_toload,"_",2)[,2]),"_",2)[,1]
#nams<-c(paste0("pat",1:22),paste0("hea",1:32))
#strsplit(files_toload[1], "_")
load("../DataRR/keggModuleData.rda")
gap_dRef_dStart_matrix_fromSmat2023<-matrix(NA, nrow=length(nams), ncol=length(names(keggModuleDataListOf3Slots[[1]])),dimnames = list(nams,names(keggModuleDataListOf3Slots[[1]])))
rownames(gap_dRef_dStart_matrix_fromSmat2023)<-nams

colnames(gap_dRef_dStart_matrix_fromSmat2023)<-names(keggModuleDataListOf3Slots[[1]])

head(gap_dRef_dStart_matrix_fromSmat2023)
#View(gap_dRef_dStart_matrix_fromSmat2023)

files_toload_full_ss <-files_toload_full[grep("dcvltn" ,files_toload_full)]

for (i in nams)#files_toload
{
  cat(i,"\n")
  #i="hea1_pat19"
  #tmp<-stringr::str_split_fixed(files_toload[i],"_|\\.",5)[,c(3:4)]
  #tmp<-stringr::str_split_fixed(files_toload[i],"_|\\.",5)[,c(4:5)]
  #load(files_toload_full[i])
  #cat(paste0("processing ",tmp, "..."),"\n")
  #gap_dRef_dStart_matrix[tmp[1],tmp[2]]<-result$predErr
  #tmpIndi1<-tmp[1]#strsplit(tmp[2],"_",1)[[1]][1]
  #tmpIndi2<-strsplit(tmp[2],".",1)[[1]][1]
  
  #idx=grep(i,files_toload_full[grep("^dcv" ,files_toload_full)]
  
  
  #idx=grep(i,files_toload_full_ss)
  idx=grep(paste(i,"\\.",sep=""),files_toload_full_ss)
  load(files_toload_full_ss[idx])
  #str(result)
  # # gap_dRef_dStart_matrix[i]<-norm(result$dRef - result$dStart,"F")
  for(j in names(keggModuleDataListOf3Slots[[1]])){
    cmpds.sel<-keggModuleDataListOf3Slots[[1]][[j]]
    incommoncpd.ref=intersect(cmpds.sel, rownames(result$dRef))
    incommoncpd.start=intersect(cmpds.sel, names(result$dStart))
    cat("how many cmpds in common start community and in module ",j,"? ",length(incommoncpd.start),"\n")
    cat("how many cmpds in common ref community and in module ",j,"? ",length(incommoncpd.start),"\n")
    union.common=union(incommoncpd.ref,incommoncpd.start)
    
    #gap_dref_dstart_norm2<-norm(as.matrix(result$dRef[union.common,] - result$dStart[union.common]),"F")
    gap_dref_dstart_norm2<-sum(as.matrix(result$dRef[union.common,] - result$dStart[union.common]))
    cat(gap_dref_dstart_norm2,"\n")
    
    gap_dRef_dStart_matrix_fromSmat2023[i,j]<-gap_dref_dstart_norm2
    
  }
  
  #rm(result)
}

head(sort(as.vector(gap_dRef_dStart_matrix_fromSmat2023),decreasing=T))
length(as.vector(gap_dRef_dStart_matrix_fromSmat2023))
#mymatrix <- matrix(
#  1:12, 
#  nrow = 4, 
#  ncol = 3, 
#  dimnames = list(c("a","b","c","d"), c("A","B","C"))
#)

col.collector=c()
row.collector=c()

for(val in head(sort(as.vector(gap_dRef_dStart_matrix_fromSmat2023),decreasing=T),100000)){
  res.find.col=find_value(gap_dRef_dStart_matrix_fromSmat2023, val)$col
  res.find.row=find_value(gap_dRef_dStart_matrix_fromSmat2023, val)$row
  cat(res.find.col,"\n")
  cat(res.find.row,"\n")
  
  col.collector=c(col.collector,res.find.col)
  row.collector=c(row.collector,res.find.row)
  
}

ModulesHighestGaps<-unique(col.collector)
indiPairsAssociatedWithModulesHighestGaps<-unique(row.collector)

rownames( keggModuleDataListOf3Slots[[2]])<-keggModuleDataListOf3Slots[[2]]$keggModulID

keggModuleDataListOf3Slots[[2]][ModulesHighestGaps,]
#          keggModulID                                               ModuleDesc             Pathway                   Unknown
#M00060      M00060          KDO2-lipid A biosynthesis, Raetz pathway, LpxL-LpxM type   Lipopolysaccharide metabolism      NA
#M00009      M00009                            Citrate cycle (TCA cycle, Krebs cycle) Central carbohydrate metabolism      NA
#M00104      M00104 Bile acid biosynthesis, cholesterol => cholate--chenodeoxycholate             Sterol biosynthesis      NA
#M00845      M00845  Arginine biosynthesis, glutamate => acetylcitrulline => arginine Arginine and proline metabolism      NA
#M00122      M00122                   Cobalamin biosynthesis, cobinamide => cobalamin Cofactor and vitamin metabolism      NA

GapsInKEGGmodules_SummOfDiffVec_SmatRelease2023_Dref_Dstart<-keggModuleDataListOf3Slots[[2]][ModulesHighestGaps,]
dim(GapsInKEGGmodules_SummOfDiffVec_SmatRelease2023_Dref_Dstart)
#find_value(gap_dRef_dStart_matrix_fromSmat2023, 135.812)
keggModuleDataListOf3Slots[[2]][colnames(pca_res$proximity),]
length(ModulesHighestGaps)

length(indiPairsAssociatedWithModulesHighestGaps)

idx.hea.associatedHighGapModules=grep("^hea",indiPairsAssociatedWithModulesHighestGaps)
length(idx.hea.associatedHighGapModules)

indiSel=indiPairsAssociatedWithModulesHighestGaps[idx.hea.associatedHighGapModules]

pdf("PCA_gap_dRef_dStart_matrix_SmatRelease2023.pdf",width = 16, height = 28)

pca_bis<-PCA(gap_dRef_dStart_matrix_fromSmat2023[indiSel,ModulesHighestGaps], scale.unit=FALSE)

plot(pca_bis,labelsize=1.5,repel=T)

dev.off()

pdf("PCAind_gap_dRef_dStart_matrix_SmatRelease2023.pdf")
fviz_pca_ind(pca_bis,labelsize=1.5,repel=T)# ,col.ind = grps
dev.off()

gap_dRef_dStart_matrix_fromSmat2023[1:5,1:5]
############################# ask chatGPT ################################
#Awesome — I’ve packaged everything as you asked:
  
#  Reusable functions module: gap_pipeline.R

#R Markdown report: gap_report.Rmd (sources the pipeline and generates an HTML report)

#Download them here:
  
#  Download gap_pipeline.R

#Download gap_report.Rmd

#How to run

#Put your CSV (e.g., gap_matrix.csv) in the same folder as the two files.

#Open gap_report.Rmd and knit to HTML. It will:
  
#  load your matrix,

#summarize + rank gaps,

#plot the histogram,

#draw a focused heatmap,

#do PCA and clustering to stratify individuals,

#(optionally) re-run key analyses after threshold filtering.

#If you prefer running it from a plain R script, you can also:

setwd("~/deconvolve_github_persicomaria/FULL/codechuncks/dcvltn_results_SmatRelease2023/")

################# first Attempt biclust r package
export_biclusters <- function(mat, n_biclust = 5, method = c("BCPlaid", "BCCC"), file_prefix = "biclust") {
  suppressPackageStartupMessages(library(biclust))
  method <- match.arg(method)
  
  # Impute NAs with column medians
  for (j in seq_len(ncol(mat))) {
    col <- mat[, j]
    if (anyNA(col)) {
      med <- median(col, na.rm = TRUE)
      col[is.na(col)] <- med
      mat[, j] <- col
    }
  }
  
  # Run biclustering
  if (method == "BCPlaid") {
    res <- biclust::biclust(as.matrix(mat), method = BCPlaid(), cluster = n_biclust)
  } else if (method == "BCCC") {
    res <- biclust::biclust(as.matrix(mat), method = BCCC(), numberOfBiclusters = n_biclust)
  }
  
  # Export each bicluster as CSV: rows = individuals, cols = KEGG modules
  for (i in seq_len(res@Number)) {
    rows <- rownames(mat)[res@RowxNumber[, i]]
    cols <- colnames(mat)[res@NumberxCol[i, ]]
    submat <- mat[rows, cols, drop = FALSE]
    fn <- sprintf("%s_cluster%d.csv", file_prefix, i)
    write.csv(submat, fn, row.names = TRUE)
    message("Exported bicluster ", i, " to ", fn, " (", length(rows), " rows × ", length(cols), " cols)")
  }
  
  return(res)
}

#install.packages("biclust")
library("biclust")
gap_mat <- load_gap_matrix("gap_matrix.csv", rownames_col = 1)

# Plaid model (ask for 5 biclusters)
biclust_res <- export_biclusters(gap_mat, n_biclust = 5, method = "BCPlaid", file_prefix = "gap_biclust")

################# second Attempt approx biclust
approx_biclustering <- function(mat, n_row_clusters = 5, n_col_clusters = 5, file_prefix = "approx_biclust") {
  # Ensure matrix
  mat <- as.matrix(mat)
  
  # Impute NAs with column medians
  for (j in seq_len(ncol(mat))) {
    col <- mat[, j]
    if (anyNA(col)) {
      med <- median(col, na.rm = TRUE)
      col[is.na(col)] <- med
      mat[, j] <- col
    }
  }
  
  # --- Row clustering (individual pairs)
  d_rows <- dist(mat, method = "euclidean")
  hc_rows <- hclust(d_rows, method = "ward.D2")
  row_groups <- cutree(hc_rows, k = n_row_clusters)
  
  # --- Column clustering (KEGG modules)
  d_cols <- dist(t(mat), method = "euclidean")
  hc_cols <- hclust(d_cols, method = "ward.D2")
  col_groups <- cutree(hc_cols, k = n_col_clusters)
  
  # --- Export submatrices
  biclust_id <- 1
  for (i in seq_len(n_row_clusters)) {
    for (j in seq_len(n_col_clusters)) {
      rows <- rownames(mat)[row_groups == i]
      cols <- colnames(mat)[col_groups == j]
      submat <- mat[rows, cols, drop = FALSE]
      if (length(rows) > 1 && length(cols) > 1) { # skip trivial 1x1 clusters
        fn <- sprintf("%s_r%d_c%d.csv", file_prefix, i, j)
        write.csv(submat, fn, row.names = TRUE)
        message("Exported bicluster row-group ", i, " × col-group ", j,
                " to ", fn, " (", length(rows), " rows × ", length(cols), " cols)")
        biclust_id <- biclust_id + 1
      }
    }
  }
  
  return(list(
    row_clusters = row_groups,
    col_clusters = col_groups,
    hc_rows = hc_rows,
    hc_cols = hc_cols
  ))
}

# Suppose you already loaded your matrix
# gap_mat <- load_gap_matrix("gap_matrix.csv", rownames_col = 1)

res <- approx_biclustering(gap_mat, n_row_clusters = 5, n_col_clusters = 5, file_prefix = "gap_approx")

# Inspect row cluster assignments (individuals → cluster)
head(res$row_clusters)

# Inspect col cluster assignments (modules → cluster)
head(res$col_clusters)

# Load your matrix
# gap_mat <- load_gap_matrix("gap_matrix.csv", rownames_col = 1)

res <- approx_biclustering(
  gap_mat, 
  n_row_clusters = 5, 
  n_col_clusters = 5,
  file_prefix = "gap_approx",
  plot_heatmap = TRUE
)

# Row and column cluster memberships
head(res$row_clusters)  # individuals → cluster ID
head(res$col_clusters)  # modules → cluster ID
#Error: C stack usage  7970720 is too close to the limit
#In addition: There were 50 or more warnings (use warnings() to see the first 50)
#Error in RStudioGD() : 
#  Shadow graphics device error: r error 4 (Error: C stack usage  7970720 is too close to the limit
#  )
#Error during wrapup: C stack usage  7969696 is too close to the limit
#Error: no more error handlers available (recursive errors?); invoking 'abort' restar

pca_res <- pca_on_gaps(gap_mat, top_modules = 50)
scores <- as.data.frame(pca_res$prcomp$x) %>%
  tibble::rownames_to_column("pair")

scores$cluster <- factor(res$row_clusters[ scores$pair ])
pdf("pcaApproxBiclustGroups_gap_dRef_dStart_matrix_SmatRelease2023.pdf", height = 15, width=58)
ggplot(scores, aes(PC1, PC2, color = cluster)) +
  geom_point(size = 3) +
  theme_minimal() +
  labs(title = "PCA of gap profiles, colored by approx row clusters")
dev.off()

#@
pca_res <- pca_on_gaps(gap_mat, top_modules = 50)

# Individuals (scores)
scores <- pca_res$scores
# Modules (loadings, scaled for plotting)
loadings <- pca_res$loadings
loadings$PC1 <- loadings$PC1 * 10   # scale arrows to be visible
loadings$PC2 <- loadings$PC2 * 10

library(ggrepel)
pdf("pcaApproxBiclustGroups_proximity_gap_dRef_dStart_matrix_SmatRelease2023.pdf", height = 15, width=58)
ggplot() +
  geom_point(data = scores, aes(x = PC1, y = PC2), color = "steelblue", alpha = 0.7) +
  geom_segment(data = loadings, aes(x = 0, y = 0, xend = PC1, yend = PC2),
               arrow = arrow(length = unit(0.2, "cm")), color = "darkred") +
  geom_text_repel(data = loadings, aes(x = PC1, y = PC2, label = kegg_module),
                  color = "darkred", size = 3) +
  theme_minimal() +
  labs(title = "PCA biplot: individuals (points) and KEGG modules (arrows)")

dev.off()

pca_res$proximity

#@
source("gap_pipeline.R")

gap_mat <- load_gap_matrix("gap_matrix.csv", rownames_col = 1)

# Quick look
head(gap_mat)


hist_plot <- plot_gap_hist(gap_mat)

# Full analysis (returns tables, plots, PCA/clusters)
res <- run_full_analysis(
  gap_mat,
  top_modules_for_heatmap = 30,
  top_pairs_for_heatmap   = 50,
  pca_top_modules         = 50,
  hclust_k                = 3,
  kmeans_k                = 3,
  threshold               = NULL,   # e.g. set to 0.5 to mask small gaps
  threshold_direction     = "abs"   # "abs", "pos", or "neg"
)

# Example: see the top deviations
res$dev_table %>% head(20)
res$top_modules_mean
names(res)
