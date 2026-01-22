# usage example
#lasagna_hea27_pat6<-drawLasagna(test1[[1]],test1[[2]],deconvoluteRes,8,8)
ele<-"hea7_pat19"
load(fileNameList_result[ele])

str(result)

deconvoluteRes<-result

fpath2 <- fileNameList_result2[ele] # see at the bottom of this script about how to derive this vector of files paths
load(fpath2)
names(result2)
#[1] "wSmatStart"               "wSmatHat"                 "wSmatRef"                 "wSmatDiffCateg"           "wStart"                  
#[6] "wHat"                     "wRef"                     "subgroups"                "finalSelectionOfBacteria" "pcatoolsRes"             
#[11] "final_variables_cmpds"   

# === your code block ===
colnames(result2$wSmatHat)<-paste0(colnames(result2$wSmatHat),'_hat')
colnames(result2$wSmatStart)<-paste0(colnames(result2$wSmatStart),'_start')
colnames(result2$wSmatRef)<-paste0(colnames(result2$wSmatRef),'_ref')

wSmat<-cbind(result2$wSmatHat, result2$wSmatStart,result2$wSmatRef)
dim(wSmat)

cmpds=result2$final_variables_cmpds


dist_csv_filename <- paste0("./lollipop_results/rawScore_distanceSummary_allPairs_", ele, ".csv")
dist_tbl<-read.csv(dist_csv_filename)
head(dist_tbl)

thresh=0.5

as.vector(dist_tbl)[[2]][as.vector(dist_tbl)[[7]]>10]
zoomInMetabs<-as.vector(dist_tbl)[[2]][as.vector(dist_tbl)[[6]]>10]
CHEMnamsKEGGCMPD[zoomInMetabs]
#c("C00024","C01209","C00343","C00025","C00026","C00022","C00092","C00283") # see row 170 (metabs from visual inspection of lollipop indi 27_8)
labelText<-ele

#457424_Bacteroides_fragilis, 411476_Bacteroides_ovatus, 999412_Clostridium_hathewayi 
sel_bact_from_wVectHM<-c("457424","411476","999412","537011")
bactList<-sel_bact_from_wVectHM

source("~/deconvolve_github_persicomaria/FULL/codechuncks/src/customizeInput2LasagnaPlot.v4.R")
test1<-customizeInput2LasagnaPlot(wSmat,#<-wSmat2lasagnaplot$hea27_pat6
                                  deconvoluteRes,#= deconvoluteMAINResultScenario_ReverseB_checkStochasticBis[[heaString]]$resOMP,
                                  cmpds,# from proc_res plus metab bact extras specific (up a cutoff on abs prmt score in wsmat)
                                  zoomInMetabs = zoomInMetabs,
                                  #nClBact,#=8#nClBact
                                  #nClCPDS,#=8#nClCPDS
                                  thresh=thresh,
                                  bactList=bactList,#names(wVecHeaIndiPlusExtras[[ele]][[2]]),
                                  labelText=labelText)
str(test1)
#List of 2
head(test1[[1]])



inputData=test1[[1]]#hea27_pat8.mat2lasagna[[1]]
finalSelectionOfBactCategories=test1[[2]]
finalSelectionOfMetabs=cmpds
zoomInMetabs = zoomInMetabs
zoomInBacts=bactList
#deconvoluteRes=deconvoluteRes_hea27_pat8
#nClBact=8
#nClCPDS=8
#labelText="hea27_pat8"
vedi<-drawLasagna<-function(inputData,
                      finalSelectionOfBactCategories,
                      finalSelectionOfMetabs,
                      zoomInMetabs,
                      zoomInBacts,# it must match bactList
                      deconvoluteRes,
                      nClBact=8,
                      nClCPDS=8,
                      labelText=" "){
  
  
  load("~/deconvolve_github_persicomaria/FULL/codechuncks/DataRR/newNAMSnewNAMSinv.rda")
  load("~/deconvolve_github_persicomaria/FULL/codechuncks/Data/CHEMnamsKEGGCMPDwithGlycansWithInv.rda")
  
  
  
  
  
  idxForSubgroupXTRS<-which(rownames(inputData) %in% test1[[2]]$hatString_xtrs ) ## factorCategories must match row order 
  
  factorCategories<-factor(sapply(stringr::str_split(rownames(inputData), "_"),function(x) x[length(x)]),levels = c("start","hat","ref"))
  
  splitIdx <- split(seq_len(nrow(inputData)), factorCategories) 
  matList <- lapply(splitIdx, function(idx) { inputData[idx, , drop = FALSE] }) 
  strip_suffix <- function(x) sub("_(hat|start|ref)$", "", x) 
  hat_ids <- strip_suffix(rownames(matList$hat)) 
  start_ids <- strip_suffix(rownames(matList$start)) 
  missing_in_start <- setdiff(hat_ids, start_ids)
  #missing_in_start 
  zeroStart <- matrix( 0, nrow = length(missing_in_start), ncol = ncol(inputData), dimnames = list( paste0(missing_in_start, "_start"), colnames(inputData) ) ) # combine original start + padded zeros 
  start_padded <- rbind(matList$start, zeroStart) # reorder start rows to match hat biological order 
  start_padded <- start_padded[ match(hat_ids, strip_suffix(rownames(start_padded))), , drop = FALSE ] 
  matList$start <- start_padded 
  #stopifnot( nrow(matList$hat) == 8, nrow(matList$start) == 8 ) 
  #str(matList)
  
  mat_start<-matList$start
  mat_hat<-matList$hat
  mat_ref<-matList$ref
  
  ######################################### ROWS CLUSTERING 
  
  row_clust <- function(mat, dist_method = "euclidean", hclust_method = "complete") {
    d <- dist(mat, method = dist_method)
    hclust(d, method = hclust_method)
  }
  # step3
  hc_start <- row_clust(matList$start)
  start_order <- hc_start$order
  # step4
  hc_ref <- row_clust(matList$ref)
  ref_order <- hc_ref$order
  # step5
  strip_suffix <- function(x) sub("_(hat|start|ref)$", "", x)
  
  hat_ids   <- strip_suffix(rownames(matList$hat))
  start_ids <- strip_suffix(rownames(matList$start))
  # start clustering order expressed as IDs
  start_id_order <- start_ids[start_order]
  
  # match hat rows to ordered start rows
  hat_match_idx <- match(start_id_order, hat_ids)
  
  # keep only matched rows (NA = xtrs or missing)
  hat_order_from_start <- hat_match_idx[!is.na(hat_match_idx)]
  
  # extra hat rows (xtrs)
  hat_extra_idx <- which(!hat_ids %in% start_ids)
  
  # final hat order
  hat_order <- c(hat_order_from_start, hat_extra_idx)
  # step6
  matList_ord <- list(
    start = matList$start[start_order, , drop = FALSE],
    hat   = matList$hat[hat_order, , drop = FALSE],
    ref   = matList$ref[ref_order, , drop = FALSE]
  )
  # step7
  clustering <- list(
    start = hc_start,
    ref   = hc_ref,
    hat   = list(
      ordered_by = "start",
      row_order = hat_order
    )
  )
  
  
  ###############################
  # COLUMN ANNOTATION (bottom) + ROW ANNOTATIONS (left)
  ###############################
  
  # Final metabolites to include
  finalSelectionOfMetabs <- colnames(mat_ref)  # or union(finalSelectionOfMetabs, zoomInMetabs)
  
  # Extract D values
  dstart <- result$dStart
  dHat   <- result$dHat
  dref   <- result$dRef
  
  myDstart <- dstart[finalSelectionOfMetabs]
  myDhat   <- dHat[finalSelectionOfMetabs]
  myDref   <- as.vector(dref)
  names(myDref) <- dimnames(dref)[[1]]
  myDref <- myDref[finalSelectionOfMetabs]
  names(myDref) <- finalSelectionOfMetabs
  
  # Symlog transform
  a <- 0.01
  symlog <- function(x) sign(x) * log10(1 + abs(x)/a)
  myDstart_t <- symlog(myDstart)
  myDhat_t   <- symlog(myDhat)
  myDref_t   <- symlog(myDref)
  
  # Check column alignment
  stopifnot(
    identical(colnames(mat_start), colnames(mat_hat)),
    identical(colnames(mat_start), colnames(mat_ref)),
    identical(colnames(mat_start), names(myDstart_t)),
    identical(colnames(mat_start), names(myDhat_t)),
    identical(colnames(mat_start), names(myDref_t))
  )
  
  # Define color function for column annotation
  a <- 0.01
  symlog <- function(x) sign(x) * log10(1 + abs(x)/a)
  
  breaks_vec <- c(-5000,-2000,-1000,-500,-100,-50,-10,-1,-0.1, 0, 0.1, 1, 10, 50, 100, 500, 1000, 2000, 5000)
  t_breaks <- symlog(breaks_vec)
  colorsFun <- colorRampPalette(c(
    "navy","blue","aquamarine","green","grey50","grey80","white",
    "white","white","yellow","gold","orange","violetred1","magenta","brown"
  ))
  color.palette <- colorsFun(n=length(breaks_vec))
  define_colFun <- colorRamp2(t_breaks, color.palette)
  
  # COLUMN ANNOTATION (bottom) — 3 stacked tracks
  column_ha_bottom <- columnAnnotation(
    Dstart = myDstart_t,
    Dhat   = myDhat_t,
    Dref   = myDref_t,
    col = list(
      Dstart = define_colFun,
      Dhat   = define_colFun,
      Dref   = define_colFun
    ),
    show_legend = FALSE
  )
  
  ##############################
  # ROW ANNOTATIONS (left) — dendrograms + lateral barplots
  ##############################
  
  # Determine consistent scaling
  start_hat_xlim <- c(0, max(c(result$wStart, result$wHat), na.rm = TRUE))
  ref_xlim <- c(0, max(result$wRef, na.rm = TRUE))
  
  # ------------------------
  # START section (top heatmap)
  # BLACK = wStart (evaluated), PALE GREY = wHat (for comparison)
  # ------------------------
  ids_start <- sub("_(hat|start|ref)$", "", rownames(mat_start))
  
  # Extract values from result object using the IDs
  wStart_vec_start <- result$wStart[ids_start]
  wHat_vec_start   <- result$wHat[ids_start]
  
  # Replace NA with 0 (for bacteria not in result)
  wStart_vec_start[is.na(wStart_vec_start)] <- 0
  wHat_vec_start[is.na(wHat_vec_start)]     <- 0
  
  row_ha_start <- rowAnnotation(
    foo = anno_empty(border = TRUE, width = unit(0.5, "cm")),
    
    wStart = anno_barplot(
      wStart_vec_start, 
      which = "row",
      gp = gpar(fill = "black"),
      width = unit(1.5, "cm"), 
      border = FALSE,
      xlim = start_hat_xlim,
      axis_param = list(
        side = "bottom", 
        labels_rot = 45,  # Vertical labels for more space
        gp = gpar(fontsize = 6)
      )
    ),
    
    wHat = anno_barplot(
      wHat_vec_start, 
      which = "row",
      gp = gpar(fill = "grey90"),
      width = unit(1.5, "cm"), 
      border = FALSE,
      xlim = start_hat_xlim,
      axis_param = list(
        side = "bottom", 
        labels_rot = 45,
        gp = gpar(fontsize = 6)
      )
    ),
    
    
    annotation_name_gp = gpar(fontsize = 9),
    annotation_name_side = "top",
    gap = unit(4, "mm")  # Increased gap between barplots
  )
  
  # ------------------------
  # HAT section (middle heatmap)
  # BLACK = wHat (evaluated), PALE GREY = wStart (for comparison)
  # Note: No dendrogram - ordered by START clustering
  # ------------------------
  ids_hat <- sub("_(hat|start|ref)$", "", rownames(mat_hat))
  
  # Extract values from result object using the IDs
  wHat_vec_hat   <- result$wHat[ids_hat]
  wStart_vec_hat <- result$wStart[ids_hat]
  
  # Replace NA with 0 (for bacteria not in result)
  wHat_vec_hat[is.na(wHat_vec_hat)]     <- 0
  wStart_vec_hat[is.na(wStart_vec_hat)] <- 0
  
  row_ha_hat <- rowAnnotation(
    foo = anno_empty(border = TRUE, width = unit(0.5, "cm")),
    wHat = anno_barplot(
      wHat_vec_hat, 
      which = "row",
      gp = gpar(fill = "black"),
      width = unit(1.5, "cm"), 
      border = FALSE,
      xlim = start_hat_xlim,
      axis_param = list(
        side = "bottom", 
        labels_rot = 45,
        gp = gpar(fontsize = 6)
      )
    ),
    wStart = anno_barplot(
      wStart_vec_hat, 
      which = "row",
      gp = gpar(fill = "grey90"),
      width = unit(1.5, "cm"), 
      border = FALSE,
      xlim = start_hat_xlim,
      axis_param = list(
        side = "bottom", 
        labels_rot = 45,
        gp = gpar(fontsize = 6)
      )
    ),
    annotation_name_gp = gpar(fontsize = 9),
    annotation_name_side = "top",
    gap = unit(4, "mm")
  )
  
  # ------------------------
  # REF section (bottom heatmap)
  # BLACK = wRef (only one component)
  # ------------------------
  ids_ref <- sub("_(hat|start|ref)$", "", rownames(mat_ref))
  
  # Extract values from result object
  wRef_vec <- result$wRef[ids_ref]
  wRef_vec[is.na(wRef_vec)] <- 0
  
  row_ha_ref <- rowAnnotation(
    foo = anno_empty(border = TRUE, width = unit(0.5, "cm")),
    wRef = anno_barplot(
      wRef_vec, 
      which = "row",
      gp = gpar(fill = "black"),
      width = unit(3, "cm"),
      border = FALSE,
      xlim = ref_xlim,
      axis_param = list(
        side = "bottom", 
        labels_rot = 90,
        gp = gpar(fontsize = 6)
      )
    ),
    annotation_name_gp = gpar(fontsize = 9),
    annotation_name_side = "top"
  )
  
  
  # ------------------------
  # HEATMAPS with DENDROGRAMS
  # ------------------------
  ####### VISUALIZE METABOLITES with color code
  labelcolors.col<-rep("black",ncol(mat_start))
  names(labelcolors.col)<-colnames(mat_start)
  labelcolors.col[zoomInMetabs]<-"red"
  
  newBothLabelsChemicals=paste(colnames(mat_start),CHEMnamsKEGGCMPD[colnames(mat_start)],sep = '_')
  colnames(mat_start)<-newBothLabelsChemicals
  colnames(mat_hat)<-newBothLabelsChemicals
  colnames(mat_ref)<-newBothLabelsChemicals
  
  mat_start2plot<-mat_start
  rownames(mat_start2plot)<- paste0(as.vector(newNAMS[stringr::str_split_fixed(rownames(mat_start2plot), "_", 2)[,1]]),"_", stringr::str_split_fixed(rownames(mat_start2plot), "_", 2)[,2])
  
  rowlabels_start <- rownames(mat_start2plot)
  
  # START heatmap - show dendrogram
  ht_start <- Heatmap(
    mat_start,
    name = "start",
    col = define_colFun,
    cluster_rows = hc_start,  # Use the clustering object
    row_order = start_order,   # But apply custom order
    cluster_columns = FALSE,
    show_row_names = TRUE,
    row_names_side="left",
    row_labels = rowlabels_start,
    row_names_gp = gpar( fontfamily="sans",#
                         fontsize = 10),
    #column_names_gp = gpar(#
     # fontsize = 9.9,#8
      #col = 'black'
      #col =as.vector(labelcolors.col)
    #),
    show_column_names = FALSE,
    left_annotation = row_ha_start,
    show_heatmap_legend = FALSE,
    row_dend_width = unit(2, "cm")  # Space for dendrogram
  )
  
  # HAT heatmap - no dendrogram (ordered by START)
  
  mat_hat2plot<-mat_hat
  rownames(mat_hat2plot)<- paste0(as.vector(newNAMS[stringr::str_split_fixed(rownames(mat_hat2plot), "_", 2)[,1]]),"_", stringr::str_split_fixed(rownames(mat_hat2plot), "_", 2)[,2])
  
  rowlabels_hat <- rownames(mat_hat2plot)
  
  ht_hat <- Heatmap(
    mat_hat,
    name = "hat",
    col = define_colFun,
    cluster_rows = FALSE,
    row_order = hat_order,
    cluster_columns = FALSE,
    show_row_names = TRUE,
    row_names_side="left",
    row_labels = rowlabels_hat,
    row_names_gp = gpar( fontfamily="sans",#
                         fontsize = 10),
    
    #column_names_gp = gpar(#
      #fontsize = 9.9,#8
      #col = 'black'
      #col =as.vector(labelcolors.col)
    #),
    show_column_names = FALSE,
    left_annotation = row_ha_hat,
    show_heatmap_legend = FALSE
  )
  
  # REF heatmap - show dendrogram
  mat_ref2plot<-mat_ref
  rownames(mat_ref2plot)<- paste0(as.vector(newNAMS[stringr::str_split_fixed(rownames(mat_ref2plot), "_", 2)[,1]]),"_", stringr::str_split_fixed(rownames(mat_ref2plot), "_", 2)[,2])
  
  rowlabels_ref <- rownames(mat_ref2plot)
  
  
  ht_ref <- Heatmap(
    mat_ref,
    name = "ref",
    col = define_colFun,
    cluster_rows = hc_ref,  # Use the clustering object
    row_order = ref_order,   # But apply custom order
    cluster_columns = FALSE,
    show_row_names = TRUE,
    row_names_side="left",
    row_labels = rowlabels_ref,
    row_names_gp = gpar( fontfamily="sans",#
                         fontsize = 10),
    
    column_names_gp = gpar(#
      fontsize = 9.9,#8
      #col = 'black'
      col =as.vector(labelcolors.col)
    ),
    show_column_names = TRUE,
    left_annotation = row_ha_ref,
    bottom_annotation = column_ha_bottom,
    row_dend_width = unit(2, "cm")  # Space for dendrogram
  )
  
  # Concatenate with spacing
  ht_list <- ht_start %v% ht_hat %v% ht_ref
  
  library(grid)
  grid::grid.newpage()
  
  fileName <- paste(labelText, "_designNewLayout_Wed21Jan2026.pdf", sep = "")
  pdf(fileName, width = 26, height = 30)  # Increased width for dendrograms
  draw(
    ht_list,
    heatmap_legend_side = "right",
    annotation_legend_side = "right",
    ht_gap = unit(8, "mm"),  # Increased gap for axis label space
    padding = unit(c(2, 2, 10, 2), "mm")  # Extra bottom padding for axis labels
  )
  dev.off()
  
}
