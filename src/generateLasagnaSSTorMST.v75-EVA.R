load("./Data/Smat_reverseA.rda")
deconvoluteRes= deconvoluteMAINResultScenario_ReverseA_checkStochastic[[heaString]]

solutionSet=names(deconvoluteRes$wHat)
SWmat.hat.case=t(t(Smat[,solutionSet]) * as.vector(deconvoluteRes$wHat))
colnames(SWmat.hat.case)<-paste0(colnames(SWmat.hat.case),'_hat',sep='')

beforeSolutionSet= names(deconvoluteRes$wStart)
SWmat.start.case=t(t(Smat[,beforeSolutionSet]) * as.vector(deconvoluteRes$wStart))
colnames(SWmat.start.case)<-paste0(colnames(SWmat.start.case),'_start',sep='')

refSet=names(deconvoluteRes$wRef)
SWmat.ref=t(t(Smat[,refSet]) * as.vector(deconvoluteRes$wRef))
colnames(SWmat.ref)<-paste0(colnames(SWmat.ref),'_ref',sep='')

wSmat<-cbind(SWmat.hat.case, SWmat.start.case,SWmat.ref)

labelText=heaString
#wSmat=tolasagnaplot

hat_xtrs=deconvoluteRes$xtrs
cmpds=PCAbacteria_allcmpdFromPCsLdgs[[heaString]]
nClBact=8#nClBact 
nClCPDS=8#nClCPDS
thresh=2.5
bactList=bactList2
#bactList2<-bactList


generateLasagnaFromwSmat = function(

# visualization of the results for cvx based algoritmic procedure
# the user can visualize the results by inspecting lateral and bottom barplots accompanying the core central heatmap where WS values are color coded
# this enables to evaluate how good are the weights provided by cvx based algoritmic procedure in approaching the d reference vector (bar at bottom)
# with a zooming on the values for PRMT metabolite scores at the level of single selected specis
# (lateral bar plot and color coded values inside the cell of the heatmap)
# STS (single pair target source datasets); in workflow MST (multiple pairs target source datasets), we want to generate plots representative of a cohort where
#chances are to have individuals have bacteria set in common;also in case of STS (single pair target source datasets)
                                    wSmat,#=tolasagnaplot
                                    deconvoluteRes,#= deconvoluteMAINResultScenario_ReverseB_checkStochasticBis[[heaString]]$resOMP,
                                    cmpds,#=PCAbacteria_allcmpdFromPCsLdgs[[heaString]] #rename to cmpds
                                    nClBact,#=8#nClBact 
                                    nClCPDS,#=8#nClCPDS
                                   thresh=NULL,#=2.5
                                 bactList,#=bactList
                                 labelText=" "
                                    ){
  library(lsa)
  library(circlize)
                                                                          
  out.list=list()

  "%w/o%" <- function(x, y) x[!x %in% y] #--  x without y
  
  
  source("./src/chmCore.R") 
  source("./src/colorRampEVA.R")
  
  load("./Data/NAMSandNAMSinv.updated.rda")
  load("./Data/CHEMnamsKEGGCMPDwithGlycansWithInv.rda")
  if(!is.null(bactList)){
    stopifnot(nClBact<=length(bactList))
  }
  
  stopifnot(length(cmpds)>=4)
  
  colorsFun=colorRampPalette( c("navy","blue","aquamarine","green","grey50","grey80","white","white","white","yellow","gold","orange","violetred1","magenta","brown"))
  
  #define color functions
  define_colFun<-function(x)
  {
    refN<-ceiling(max(abs(range(x))))
    breakN=seq.int(-refN, refN, length.out=52)
    col_fun = colorRampEVA(breakN,colorsFun(51))
    return(col_fun)
  }
  
########### extract relevant info from RESULTS OF DECONVOLUTION PROCEDURE  ##################################################################
  
  wHat=as.vector(deconvoluteRes$wHat)
  names(wHat)<-names(deconvoluteRes$wHat)
  wstart=deconvoluteRes$wStart
  wref=deconvoluteRes$wRef
  
  dref=deconvoluteRes$dHat
  dHat=deconvoluteRes$dRef
  dstart=deconvoluteRes$dStart
  
  start_shrd=deconvoluteRes$shrd
  start_spcfc=deconvoluteRes$case.spcfc
  
  hat_shrd=deconvoluteRes$shrd
  hat_spcfc=deconvoluteRes$case.spcfc
  hat_xtrs=deconvoluteRes$xtrs
  
  ref_shrd=deconvoluteRes$shrd
  ref_spcfc=deconvoluteRes$ref.spcfc
  predErr=round(deconvoluteRes$predErr,2)

####################################################################################################################################################
############# start management of species filtering, a lasagna plot of reduced dataset is wanted ################################################################################################ 
####################################################################################################################################################
# here I am generating the updated in size inputData: the user is interested in visualizing ONLY a reduced dataset by threshold

# THIS IS REQUIRED BECAUSE EXTRAS WERE NOT IN WSTART BY DEFINITION OF EXTRAS
if(!is.null(hat_xtrs)){
  wstart.updated=c(as.vector(wstart),rep(0,len=length(hat_xtrs)))
  names(wstart.updated)<-c(names(wstart),hat_xtrs)
}else{wstart.updated<-wstart}


#defining bacteria exceeding threshold and in the bactList
  cat("this is the threshold to filter out not changing enough bacteria in start community of case: ",thresh,"\n")

  finalBactList=union(names(wHat)[abs(wHat - wstart.updated) >= thresh],bactList)
 
  #MANAGING THE SUBGROUP LIST FOR HEATMAP ROW LABELS COLORING ACCORDING TO COLOR CODE
  
  hat_shrd_diff =  hat_shrd[hat_shrd %in% finalBactList]
  hat_spcfc_diff = hat_spcfc[hat_spcfc %in% finalBactList]
  hat_xtrs_diff = hat_xtrs[hat_xtrs %in% finalBactList] #Eva added
  
  # this set is managed at row 315
  #hat_xtrs, # NULL or overlap set of bacteria that have been detected both in REF COMMUNITY and SOURCE COMMUNITY
  
  start_shrd_diff =  start_shrd[start_shrd %in% finalBactList]
  start_spcfc_diff = start_spcfc[start_spcfc %in% finalBactList]
  
  #selectedSpeciesByColSumsThreshRef.withoutStringRef=stringr::str_split_fixed(selectedSpeciesByColSumsThreshRef, "_", 2)[,1]
  
  ref_shrd_diff = ref_shrd[ref_shrd%in%finalBactList]
  ref_spcfc_diff = ref_spcfc[ref_spcfc%in%finalBactList]
 
  ## making correct strings 
  hatString_shrd =  paste(hat_shrd_diff,'_hat',sep="")
  hatString_spcfc = paste(hat_spcfc_diff,'_hat',sep="")
  hatString_xtrs = paste(hat_xtrs_diff,'_hat',sep="")
  
  startString_shrd =  paste(start_shrd_diff,'_start',sep="")
  startString_spcfc = paste(start_spcfc_diff,'_start',sep="")
  
  refString_shrd = paste(ref_shrd_diff,'_ref',sep="")
  refString_spcfc = paste(ref_spcfc_diff,'_ref',sep="")
  
  
  finalSelection=c(hatString_shrd,hatString_spcfc,hatString_xtrs,startString_shrd,startString_spcfc,refString_shrd,refString_spcfc)
  
  inputData<- t(as.matrix(wSmat))[finalSelection,cmpds]
  #rm(wSmat)
  
  # DO I NEED THIS ?
  wstart_diff=wstart[which(names(wstart) %in% finalBactList)]
  wHat_diff=wHat[which(names(wHat) %in% finalBactList)]
  wref_diff=wref[which(names(wref) %in% finalBactList)]
  


############## cosine based dist CLUSTERING ..############
  cat("now the size for swmat is:\n")
  cat(dim(inputData),"\n")
 
  before=rownames(inputData)
  #inputData <- inputData[which(rowSums(inputData)!=0), ]
  
  cat("again:",dim(inputData),"\n")
  after=rownames(inputData)
  cat("removing following bacteria because they provide always zero prmt scores for cmpds of choice: ", setdiff(before,after),"\n")
  #inputData <- inputData[apply(inputData, 1, function(row) !all(row == 0)), ]
  #head(inputData)
  #inputData[is.infinite(inputData)] <- max(inputData[is.finite(inputData)], na.rm = TRUE)
  
  # Step 1: Compute cosine similarity matrix
  #library(lsa)
  cosine_similarity_mat <- cosine(t(inputData))
  cosine_similarity_mat[which(cosine_similarity_mat=="NaN")]<-0
 # View(cosine_similarity_mat)
  #similarity_matrix <- cosine_similarity()
  
  # Step 2: Convert similarity to distance
  # Distance = 1 - similarity
  distance_matrix <- as.dist(1 - cosine_similarity_mat)
 # View(distance_matrix)
  bacteria.clust=hclust(distance_matrix)# dist(inputData)
 
  cat("clustering from full swmat\n")
  dend = as.dendrogram(bacteria.clust)
  dend = color_branches(dend, k = nClBact)  
  
  cmpds.clust=hclust(dist(t(inputData)))
  #@nClCPDS=4
  dendcpd = as.dendrogram(cmpds.clust)
  dendcpd = color_branches(dendcpd, k = nClCPDS)
  ######################################################## barplots alias rows annotations ##################################
  #### attempt to tackle the barplot ordering error Tue 12-11-24 using match function
  # values of the start community to be visualized in the rows-barplot
  
  tmpVec2wStartBARPLOT.full=rep(0,len=dim(inputData)[1]) #length(all.uni)) 
  
  names(tmpVec2wStartBARPLOT.full)<-rownames(inputData)#
  new.names.wstart<-paste(names(wstart),'_start',sep="")
  tmp.names2startBarplot=paste(names(wstart)[match(names(tmpVec2wStartBARPLOT.full),new.names.wstart)],'_start',sep="")
  tmpVec2wStartBARPLOT.full[tmp.names2startBarplot]<-as.vector(wstart[match(names(tmpVec2wStartBARPLOT.full),new.names.wstart)])
  
  tmpVec2wStartBARPLOT.full=tmpVec2wStartBARPLOT.full[-which(is.na( tmpVec2wStartBARPLOT.full))]
  #tail(tmpVec2wStartBARPLOT.full)
 
  
  # estimated values to be visualized in the rows-barplot
  tmpVec2wHatBARPLOT.full = rep(0,len=dim(inputData)[1]) #length(all.uni)) #
  names(tmpVec2wHatBARPLOT.full)<-rownames(inputData)#[as.hclust(dend)[3]$order]
  
  new.names.wHat<-paste(names(wHat),'_hat',sep="")
  tmp.names2hatBarplot=paste(names(wHat)[match(names(tmpVec2wHatBARPLOT.full),new.names.wHat)],'_hat',sep="")
  tmpVec2wHatBARPLOT.full[tmp.names2hatBarplot]<-as.vector(wHat[match(names(tmpVec2wHatBARPLOT.full),new.names.wHat)])
  
  tmpVec2wHatBARPLOT.full=tmpVec2wHatBARPLOT.full[-which(is.na( tmpVec2wHatBARPLOT.full))]
  
  cat(length(tmpVec2wHatBARPLOT.full),"\n")
  
  # values of ref community to be visualized in the rows-barplot
  tmpVec2wRefBARPLOT.full = rep(0,len=dim(inputData)[1]) # remeber that in this code the ref is the PATIENT
  names(tmpVec2wRefBARPLOT.full)<-rownames(inputData)#[as.hclust(dend)[3]$order]
  
  new.names.wRef<-paste(names(wref),'_ref',sep="")
  tmp.names2refBarplot=paste(names(wref)[match(names(tmpVec2wRefBARPLOT.full),new.names.wRef)],'_ref',sep="")
  tmpVec2wRefBARPLOT.full[tmp.names2refBarplot]<-as.vector(wref[match(names(tmpVec2wRefBARPLOT.full),new.names.wRef)])
  
  tmpVec2wRefBARPLOT.full=tmpVec2wRefBARPLOT.full[-which(is.na( tmpVec2wRefBARPLOT.full))]
  
  cat("info for barplot wref \n")
  cat(tmpVec2wRefBARPLOT.full,"\n")

  cat("info for barplot wHat \n")
  cat(tmpVec2wHatBARPLOT.full,"\n")
  
  #length(tmpVec2wHatBARPLOT.full)
  row_ha = rowAnnotation(foo = anno_empty(border = TRUE),
                         "wR" = anno_barplot(tmpVec2wRefBARPLOT.full,
                                                  which = "row",
                                                  height = 10, 
                                                  gp=gpar(fill=rep("grey80",len=length(tmpVec2wRefBARPLOT.full)))
                         ),
                         "wH" = anno_barplot( tmpVec2wHatBARPLOT.full, which = "row",
                                                       height = 10,
                                                       gp=gpar(fill=rep("grey40",len=length(tmpVec2wHatBARPLOT.full)))
                         ),"wS" = anno_barplot( tmpVec2wStartBARPLOT.full, which = "row",
                                                       height = 10,
                                                       gp=gpar(fill=rep("grey30",len=length(tmpVec2wStartBARPLOT.full)))
                         )
  )
  ##################### associating Dref values to colors ###################################################################
  # check if compounds names are associated to PRMT scores
  
  log10forPlot<-function(x)
  {
  x[which(abs(x)<1e-4)]<-0
  tmp<-log10(abs(x*10^4))
  tmp[which(tmp=="-Inf")]<-0
  res<-tmp*sign(x)
  #res<-tmp
  return(res)
  }
  
  myDstart<-dstart[cmpds]
  myDhat<-dHat[cmpds]
  
  myDref<-as.vector(dref)
  names(myDref)<-dimnames(dref)[[1]]
  
  myDref<-myDref[cmpds]
#idx= which(dimnames(dref)[[1]] %in% cmpds)
#names(myDref)[idx]<-dimnames(dref)[[1]][idx]

  log10_myDstart<-log10forPlot(myDstart)
  log10_myDhat<-log10forPlot(myDhat)
  log10_myDref<-log10forPlot(myDref)

  log10_inputData<-log10forPlot(inputData)
  
  col_fun<-define_colFun(x=as.vector(log10_inputData))
  col_fun_Dboth<-define_colFun(x=c(as.vector(log10_myDstart),as.vector(log10_myDhat),as.vector(log10_myDref)))
  
  ############################## generate COL ANNOTATION (METABOLITES OF THE METABOLIC POTENTIAL OF TWO MICROBIAL CONSORTIA, THE SOLUTION CONSORTIUM AND THE REFERENCE CONSORTIUM )
  column_ha_bottom=columnAnnotation("Dstart"=log10_myDstart,
                                    "Dhat"=log10_myDhat,
                                    "Dref"=log10_myDref,
                                    col = list("Dstart"= col_fun_Dboth,
                                               "Dhat" = col_fun_Dboth,
                                               "Dref" = col_fun_Dboth,
                                               simple_anno_size = unit(0.5, "cm"),
                                               annotation_legend_param = list(legend_direction = "vertical",
                                                                              legend_width = unit(2,   "cm") )
                                    )
  )
  #@hat_xtrs=NULL
  if (is.null(hat_xtrs)) {
    
    cat("creating labelcolor vector only case set no extras \n")
    
    labelcolors.row<-rownames(log10_inputData)
    cat("here we have updated dimension of matrix\n")
    cat(dim(log10_inputData),"\n")
    cat(labelcolors.row,"\n")
   
    idx.ForHatSHRD=which(rownames(log10_inputData) %in% hatString_shrd)
    names(labelcolors.row)[idx.ForHatSHRD]<- "darkolivegreen3"
    
    cat(names(labelcolors.row),"\n")
   
    idx.ForHatSPCFC = which(rownames(log10_inputData) %in% hatString_spcfc)
    
    names(labelcolors.row)[idx.ForHatSPCFC]<- "blue"
    
    cat(names(labelcolors.row),"\n")
    
    idx.ForStartSHRD = which(rownames(log10_inputData) %in% startString_shrd)
    

    names(labelcolors.row)[idx.ForStartSHRD] <- 'darkgreen'
    #start_intxtrs='salmon',
    cat(names(labelcolors.row),"\n")
    
   
    idx.ForStartSPCFC = which(rownames(log10_inputData) %in% startString_spcfc)
    names(labelcolors.row)[idx.ForStartSPCFC] <- 'navy'
    cat(names(labelcolors.row),"\n")
    
    idx.ForRefSHRD = which(rownames(log10_inputData) %in% refString_shrd)
    
    names(labelcolors.row)[idx.ForRefSHRD] <- 'limegreen'
    
    cat(which(rownames(log10_inputData) %in% refString_shrd),"\n")
    cat(names(labelcolors.row),"\n")
    
    #@ref_spcfc=colnames(inputdata2VisualFxPCAtraj[[heaString]][["ref.spcfc"]])
    names(labelcolors.row)[which(rownames(log10_inputData) %in% refString_spcfc)] <- 'violet'
    #
    cat("here we aaaaaaaaare\n")
    cat(which(rownames(log10_inputData) %in% refString_spcfc),"\n")
    cat(names(labelcolors.row),"\n")
    
    labelcolors.row.nullhat_xtrs<-rownames(log10_inputData)
    names(labelcolors.row.nullhat_xtrs)<-names(labelcolors.row)
    
    cat(length(labelcolors.row.nullhat_xtrs),"\n")
    cat(names(labelcolors.row.nullhat_xtrs),"\n")
    cat("end generating labelcolors\n")
    
    # clustering 
    #inputData=inputData[,cmpds]
    #bact_dist_obj<- as.dist((1-cor(t(log10_inputData)))/2) # pearson based correlation
    #bacteria.clust<- hclust(bact_dist_obj)
    #nClBact=4
    #cat("clustering from full swmat\n")
    #memb <- cutree(bacteria.clust, k = 10)
    #cat(memb,"\n")
    #dend = as.dendrogram(bacteria.clust)
    #dend = color_branches(dend, k = nClBact)  
    
    
    #cmpds_dist_obj<- as.dist((1-cor(log10_inputData))/2) # pearson based correlation
    #cmpds.clust=hclust(cmpds_dist_obj)
    #nClCPDS=4
    #dendcpd = as.dendrogram(cmpds.clust)
    #dendcpd = color_branches(dendcpd, k = nClCPDS)
    
    
    datareduced3plot<-log10_inputData
    
   rownames(datareduced3plot)<- paste0(as.vector(newNAMS[stringr::str_split_fixed(rownames(datareduced3plot), "_", 2)[,1]]),"_", stringr::str_split_fixed(rownames(datareduced3plot), "_", 2)[,2])
    #cat("calling hm function for disjoint set\n")
    #cat(rownames( datareduced3plot),"\n")
    #cat(labelcolors.row.nullhat_xtrs,"\n")
    colnames(datareduced3plot)<-  CHEMnamsKEGGCMPD[colnames(datareduced3plot)]
    
   # hm.fullORreduced<-heatmapDisjointBacteriaSet(
    #  datareduced3plot,
     # col_fun=col_fun,
      #dend=dend,
      #dendcpd=dendcpd,
      #labelcolors.row.nullhat_xtrs,
      #row_ha,
      #column_ha_bottom,
      #nClBact=6,
      #nClCPDS=4#,
      #show_rD=TRUE,
      #show_cD=TRUE
    #) 
    
    hmD<-Heatmap(
                   datareduced3plot,
                   name="SWmat values",
                   col=col_fun,
                   #na_col = "black",
                   column_title = paste0(labelText,'_predErr',predErr,sep=""),
                   column_title_gp = gpar(fontsize = 20, fontface = "bold"),
                   cluster_rows=dend,#we use the order provided by hclust
                   row_split = nClBact,
                   show_row_dend=TRUE,
                   row_dend_side = "left",
                   row_dend_width = unit(6, "cm"),
                   
                   row_dend_reorder = F,
                   
                   show_column_dend=TRUE,
                   cluster_columns=dendcpd,
                   column_split = nClCPDS,
                   row_gap = unit(3, "mm"), column_gap = unit(3, "mm"), border = TRUE,
                   column_dend_reorder = FALSE,
                   row_names_gp = gpar( fontfamily="sans",#
                                        fontsize = 9.1,    #
                                        col = as.vector(names(labelcolors.row))#,
                                        #fontface=names(ffaces.row)
                   ),
                   
                   column_names_gp = gpar(#
                     fontsize = 8,
                     col = 'black'
                   ),
                   
                   rect_gp = gpar(col = "black",lw=0.1),
                   na_col = "grey70",
                   
                   
                   show_row_names = TRUE,
                   
                   row_names_side="left",
                   
                   show_heatmap_legend = TRUE ,
                   
                   column_names_rot = 45,
                   
                   left_annotation = row_ha,
                   
                   bottom_annotation  = column_ha_bottom,
                   
                   heatmap_height = unit(33, "cm") ,
                   
                   heatmap_legend_param = list(
                     
                     legend_direction = "vertical",
                     
                     legend_width = unit(6, "cm"))
                   
)
    
    
  } else if(!is.null(hat_xtrs)){
    cat("creating labelcolor vector only case set no extras \n")
    
    labelcolors.row<-rownames(log10_inputData)
    cat("here we have updated dimension of matrix\n")
    cat(dim(log10_inputData),"\n")
    cat("here we have rownames of the matrix2hm\n")
    cat(labelcolors.row,"\n")
    #names(labelcolors.row)[which(rownames(inputData) %in% hat_shrd)]<- "darkolivegreen3"
    cat("here we have hatString_shrd \n")
    cat(hatString_shrd,"\n")
    cat("here we have hatString_xtrs \n")
    cat(hatString_xtrs,"\n")
    
    
    idx.ForHatSHRD=which(rownames(log10_inputData) %in% hatString_shrd)
    
    names(labelcolors.row)[idx.ForHatSHRD]<- "darkolivegreen3"
    cat("here it works shrd HAT\n")
    cat(paste(hat_shrd,'_hat',sep=""),"\n")
    cat(idx.ForHatSHRD,"\n")
    cat(names(labelcolors.row),"\n")
    
    idx.ForHatSPCFC = which(rownames(log10_inputData) %in% hatString_spcfc)
    
    names(labelcolors.row)[idx.ForHatSPCFC]<- "blue"
    
    
    idx.ForHatXTRS = which(rownames(log10_inputData) %in% hatString_xtrs)
    
    names(labelcolors.row)[idx.ForHatXTRS]<- "orange"
    
    cat(names(labelcolors.row),"\n")
    
    idx.ForStartSHRD = which(rownames(log10_inputData) %in% startString_shrd)
    
    
    names(labelcolors.row)[idx.ForStartSHRD] <- 'darkgreen'
    #start_intxtrs='salmon',
    cat(names(labelcolors.row),"\n")
    
    
    idx.ForStartSPCFC = which(rownames(log10_inputData) %in% startString_spcfc)
    names(labelcolors.row)[idx.ForStartSPCFC] <- 'navy'
    
    #start_xtrs=sub('hat','start',hat_xtrs)
    #idx.ForStartXTRS = which(rownames(log10_inputData) %in% paste(start_xtrs,'_start',sep = ""))
    #names(labelcolors.row)[idx.ForStartXTRS] <- 'grey40'
    
    cat(names(labelcolors.row),"\n")
    idx.ForRefSHRD=which(rownames(log10_inputData) %in% refString_shrd)
    names(labelcolors.row)[idx.ForRefSHRD] <- 'limegreen'
    
    cat("here we aaaaaaaaare shrd ref\n")
    cat(paste(ref_shrd,'_ref',sep = ""),"\n")
    cat(idx.ForRefSHRD,"\n")
    cat(names(labelcolors.row),"\n")
    
    #@ref_spcfc=colnames(inputdata2VisualFxPCAtraj[[heaString]][["ref.spcfc"]])
   
    idx.ForRefSPCFC=which(rownames(log10_inputData) %in% refString_spcfc)
    names(labelcolors.row)[idx.ForRefSPCFC] <- 'violet'
    #
   
    cat("here we aaaaaaaaare ref spcf \n")
    cat(paste(ref_spcfc,'_ref',sep = ""),"\n")
    cat(idx.ForRefSPCFC,"\n")
    cat(names(labelcolors.row),"\n")
    
    
    labelcolors.row.hat_xtrs<-rownames(log10_inputData)
    names(labelcolors.row.hat_xtrs)<-names(labelcolors.row)
    
    cat(length(labelcolors.row.hat_xtrs),"\n")
    cat(names(labelcolors.row.hat_xtrs),"\n")
    cat("end generating labelcolors\n")
    

    datareduced3plot<-log10_inputData
    
    rownames(datareduced3plot)<- paste0(as.vector(newNAMS[stringr::str_split_fixed(rownames(datareduced3plot), "_", 2)[,1]]),"_", stringr::str_split_fixed(rownames(datareduced3plot), "_", 2)[,2])

    newBothLabelsChemicals=paste(colnames(datareduced3plot),CHEMnamsKEGGCMPD[colnames(datareduced3plot)],sep = '_')
    colnames(datareduced3plot)<-newBothLabelsChemicals  

    
    hmD<-Heatmap(
      datareduced3plot,
      name="SWmat values",
      col=col_fun,
      #na_col = "black",
      column_title = paste0(labelText,'_predErr',predErr,sep=""),
      column_title_gp = gpar(fontsize = 20, fontface = "bold"),
      cluster_rows=dend,#we use the order provided by hclust
      row_split = nClBact,
      show_row_dend=TRUE,
      row_dend_side = "left",
      row_dend_width = unit(6, "cm"),
      
      row_dend_reorder = F,
      
      show_column_dend=TRUE,
      cluster_columns=dendcpd,
      column_split = nClCPDS,
      row_gap = unit(3, "mm"), column_gap = unit(3, "mm"), border = TRUE,
      column_dend_reorder = FALSE,
      row_names_gp = gpar( fontfamily="sans",#
                           fontsize = 9.5,    #
                           col =as.vector(names(labelcolors.row))#labelcolors.row#,
                           #fontface=names(ffaces.row)
      ),
      
      column_names_gp = gpar(#
        fontsize = 8,
        col = 'black'
      ),
      
      rect_gp = gpar(col = "black",lw=0.1),
      na_col = "grey70",
      
      
      show_row_names = TRUE,
      
      row_names_side="left",
      
      show_heatmap_legend = TRUE ,
      
      column_names_rot = 45,
      
      left_annotation = row_ha,
      
      bottom_annotation  = column_ha_bottom,
      
      heatmap_height = unit(33, "cm") ,
      
      heatmap_legend_param = list(
        
        legend_direction = "vertical",
        
        legend_width = unit(6, "cm"))
      
    )
  }
  
######################## LASAGNA PLOT AIMED AT EXPLORING THE GOODNESS OF ALGORITHMIC SOLUTION FOR DISJOINT SETS OF BACTERIA, ONE SET BEING SUBSET OF REFERENCE COMMUNITY, THE OTHER BEING THE ALGORITHMIC SOLUTION OF DECONVOLVE PROCEDURE; THE CODE IN THIS R SCRIPT GENERATE A COMPLEX HEATMAP WITH CENTRAL HEATMAP, LATERAL BARPLOTS AND BOTTOM BARPLOTS; AT THE BOTTOM OF THE HEATMAP THERE ARE TWO BARPLOTS SHOWING ESTIMATED METABOLOME DERIVED FROM ALGORITHMIC SELECTION OF DIGITAL BACTERIA IN PROVIDED DICTIONARY BACTERIA SELECTION CAN BE INSPECT TOGETHER WITH BACTERIA BELONGING TO SET OF REFERENCE MICROBIAL COMMUNITY SO THAT THE USER CAN COMPARE HOW CLOSE OR FAR IS THE OUTPUTTED COMMUNITY RESPECT THE REFERENCE; IN THIS VISUALIZATION OUTPUTTE BACTERIA SET IS A disjoint BACTERIA SET RESPECT MICROBIAL SET CONSTITUTING THE REFERENCE COMMUNITY; THE VALUES OF THE HEATMAP ARE DERIVED FROM PRMT METABOLITE SCORES  MULTIPLIED BY PROCEDURE OUTPUTTED weights; PRMT SCORES ARE AN ENCODING USED TO DERIVE DIGITAL MICROBES AS DICTIONARY OF SINGLE MICROBE METABOLIC POTENTIAL COLLECTION

############################## ROW LABELS COLOR AND FONT#####################################################

  return(hmD)
  
}

