## ----setting,required object and libraries: -----codechunkLabel: -----------
#source("~/deconvolve_github_persicomaria/FULL/codechuncks/src/1_ldgsFgv3.R")
library(ComplexHeatmap)
library(ggrepel)
library(dplyr)
library(tibble)
library(gridExtra)
library(grid)

library("lsa")
source("~/deconvolve_github_persicomaria/FULL/codechuncks/src/generateLasagnaSSTorMST.v83.R")
## ----case use: -----codechunkLabel: -------------------------------------------
setwd("~/deconvolve_github_persicomaria/FULL/codechuncks/")


# based on pca_clusterProximity_biplot there are interesting pairs to be inspected by lasagna plot
#result2 <- processResults(result, Smat2, bactNams = NULL, chemNams = NULL,bactSel = c("PCA", "thresh"), cmpdSel = c("PCA", "thresh"),
#                          bactThresh = 0.1, cmpdThresh = 5, bactPCAthresh = 5, cmpdPCAthresh = 0.1, removeVar=0.1)

interestingPairs=c("hea2_pat1","hea32_pat8","hea3_pat9","hea29_pat8","hea31_pat8","hea26_pat8","hea18_pat9","hea28_pat8")
#@
collectorRES2=list()
collectorRES=list()
collectorCMPDS=c()
for(ele in interestingPairs){
  collectorRES[[ele]]=list()
  collectorRES2[[ele]]=list()

  str2loadres2=paste("/home/maria/deconvolve_github_persicomaria/FULL/codechuncks/ReverseB_Smat_18Sept2025/proc_res_WvecRescaled_ReverseB_smat18Sept2025_",
                  ele,
                  ".rda",sep="")
  load(str2loadres2) #abemus result2 ele_alias_pairName

  colnames(result2$wSmatHat)<-paste0(colnames(result2$wSmatHat),'_hat')
  colnames(result2$wSmatStart)<-paste0(colnames(result2$wSmatStart),'_start')
  colnames(result2$wSmatRef)<-paste0(colnames(result2$wSmatRef),'_ref')

  wSmat<-cbind(result2$wSmatHat, result2$wSmatStart,result2$wSmatRef)

  collectorRES2[[ele]]<-wSmat

  str2loadres=paste("/home/maria/deconvolve_github_persicomaria/FULL/codechuncks/ReverseB_Smat_18Sept2025/dcvltn_WvecRescaled_Smat18Sept2025_",
                      ele,
                      ".rda",sep="")
  load(str2loadres)

  collectorRES[[ele]]<-result

  collectorCMPDS=c(collectorCMPDS,result2$final_variables_cmpds)

}


collectorCMPDS=unique(collectorCMPDS)

for(ele in interestingPairs){


  hm<-generateLasagnaFromwSmat(
    wSmat=collectorRES2[[ele]],
    deconvoluteRes=collectorRES[[ele]],
    cmpds= collectorCMPDS,#result2_hea8_pat10$final_variables_cmpds,
    nClBact = 8,
    nClCPDS = 8,
    thresh=2.5,
    bactList=NULL,#c("1121101",     "1125630",     "1130798"  ) ,
    labelText=ele )

  fileName=paste('/home/maria/deconvolve_github_persicomaria/FULL/codechuncks/',ele,'_unionOfMetabsInterestingIndiPairs_lasagnaplot.pdf',sep = "")
  pdf(fileName, width =16, height=18)
  plot(hm)
  dev.off()

}

# other metabolites sets:-------------------------------------------------------------

common_with_set251=intersect(set251,rownames(wSmat_hea8_pat10))

hm<-generateLasagnaFromwSmat(
  wSmat=wSmat_hea8_pat10,
  deconvoluteRes=result_hea8_pat10,
  cmpds= common_with_set251,#result2_hea8_pat10$final_variables_cmpds,
  nClBact = 8,
  nClCPDS = 8,
  thresh=2.5,
  bactList=NULL,#c("1121101",     "1125630",     "1130798"  ) ,
  labelText=heaString
)
fileName=paste('/home/maria/deconvolve_github_persicomaria/FULL/codechuncks/',heaString,'_common_with_set251_lasagnaplot.pdf',sep = "")
pdf(fileName, width =16, height=18)
plot(hm)
dev.off()


# initial comments:-------------------------------------------------------------
#
# we observe

## ----to be sourced 0a-------- codechunkLabel:  -------------------------------------------------------------------------------------------------------
#setwd("Y:/000020-Shares/999990-rcxag/Projects/1_Internal/1_MethodDevelopment/deconvolve_FULLvignette-main") #for Eva

#load("./Data/Smat_reverseA.rda")
#load("deconvoluteMAINResultScenario_ReverseA.rdata")
#load("./Data/compoundsInEach_KEGG_Module.list.rda")
#heaString<-"hea3"
#deconvoluteRes<-deconvoluteMAINResultScenario_ReverseA[[heaString]]$resOMP
#load("./Data/CHEMnamsKEGGCMPDwithGlycansWithInv.rda")
#chemNams <- CHEMnamsKEGGCMPD
#load("./Data/newNAMSandINVnams.updated.rda")
#bactNams <- newNAMS

#prepRes<-processResults(deconvoluteRes, Smat=S_reverseA, bactNams=bactNams, chemNams=chemNams)

#Smat<-S_reverseA

#Wed 14-5-25
deconvoluteRes<-result_hea29_pat8#deconvoluteMAINResultScenario_ReverseBfarPROTO$hea1$resOMP
#deconvoluteRes<-deconvoluteMAINResultScenario_ReverseBclosePROTO$hea1$resnoOMP
#solutionSet<-names(deconvoluteRes$wHat)

#SWmat.hat.case=t(t(Smat[,solutionSet]) * as.vector(deconvoluteRes$wHat))
#colnames(SWmat.hat.case)<-paste0(colnames(SWmat.hat.case),'_hat',sep='')

#beforeSolutionSet= names(deconvoluteRes$wStart)
#SWmat.start.case=t(t(Smat[,beforeSolutionSet]) * as.vector(deconvoluteRes$wStart))
#colnames(SWmat.start.case)<-paste0(colnames(SWmat.start.case),'_start',sep='')

#refSet=names(deconvoluteRes$wRef)

#SWmat.ref=t(t(Smat[,refSet]) * as.vector(deconvoluteRes$wRef))
#colnames(SWmat.ref)<-paste0(colnames(SWmat.ref),'_ref',sep='')
names(result2_hea29_pat8)
wSmat<-wSmat_hea29_pat8#cbind(SWmat.hat.case, SWmat.start.case,SWmat.ref)
dim(wSmat_hea29_pat8)
dim(wSmat)
# ending here Wed 14-5-25
#i=1
#heaString<-paste('hea',i,sep="")
#labelText<-"hea27_pat6"

#bactList<-NULL#c("1384484","658089","742725","469610","1349822","1118060","428125","411471","61171","762968","585394","657314","470146")
#cmpds<-result2$final_variables_cmpds#compoundsInkeggModID[["M00019"]]
#hat_xtrs=deconvoluteRes$xtrs
#cmpds=PCAbacteria_allcmpdFromPCsLdgs[[heaString]]
#nClBact=8#nClBact
#nClCPDS=8#nClCPDS
#thresh=2.5
##bactList=NULL#bactList2
#deconvoluteRes<-result
#bactList2<-bactList

#bactList=unique(c(sample(ExtraSpeciesSet,3,replace = F),
#                  sample(deconvoluteMAINResultScenario_ReverseB_checkStochasticBis[[heaString]]$resOMP$case.spcfc,3,replace = F),
#                  sample(deconvoluteMAINResultScenario_ReverseB_checkStochasticBis[[heaString]]$resOMP$shrd,3,replace = F),
#                  sample(deconvoluteMAINResultScenario_ReverseB_checkStochasticBis[[heaString]]$resOMP$ref.spcfc,3,replace=F)
#))
#generateLasagnaFromwSmat = function(

  # visualization of the results for cvx based algoritmic procedure
  # the user can visualize the results by inspecting lateral and bottom barplots accompanying the core central heatmap where WS values are color coded
  # this enables to evaluate how good are the weights provided by cvx based algoritmic procedure in approaching the d reference vector (bar at bottom)
  # with a zooming on the values for PRMT metabolite scores at the level of single selected specis
  # (lateral bar plot and color coded values inside the cell of the heatmap)
  # STS (single pair target source datasets); in workflow MST (multiple pairs target source datasets), we want to generate plots representative of a cohort where
  #chances are to have individuals have bacteria set in common;also in case of STS (single pair target source datasets)
  wSmat#,#=tolasagnaplot
  deconvoluteRes#,#= deconvoluteMAINResultScenario_ReverseB_checkStochasticBis[[heaString]]$resOMP,
  cmpds=result2_hea29_pat8$final_variables_cmpds #PCAbacteria_allcmpdFromPCsLdgs[[heaString]] #rename to cmpds
  nClBact=8#nClBact
  nClCPDS=8#nClCPDS
  thresh=2.5
  bactList=NULL#,#=bactList
  labelText=" "
#){
  library(lsa)
  library(circlize)
  library(dendextend)
  library(ComplexHeatmap)

  "%w/o%" <- function(x, y) x[!x %in% y] #--  x without y

  source("./src/chmCore.R")
  source("./src/colorRampEVA.R")

  load("~/deconvolve_github_persicomaria/FULL/codechuncks/DataRR/newNAMSnewNAMSinv.rda")
  load("~/deconvolve_github_persicomaria/FULL/codechuncks/Data/CHEMnamsKEGGCMPDwithGlycansWithInv.rda")
  cat("now bactList check\n")

  if(is.null(bactList) && is.null(thresh)) {
    stop("you have to define bactList or threshold")
  }
  #bactList<-NULL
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

  dref=deconvoluteRes$dRef
  dHat=deconvoluteRes$dHat
  #str(dHat)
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
  #hatString_shrd =  paste(hat_shrd_diff,'_hat',sep="")
  if(length(hat_shrd_diff)==0){hatString_shrd = hat_shrd_diff}else{hatString_shrd = paste(hat_shrd_diff,'_hat',sep="")}
  #hatString_spcfc = paste(hat_spcfc_diff,'_hat',sep="")

  if(length(hat_spcfc_diff)==0){hatString_spcfc = hat_spcfc_diff}else{hatString_spcfc = paste(hat_spcfc_diff,'_hat',sep="")}

  if(length(hat_xtrs_diff)==0){hatString_xtrs = hat_xtrs_diff}else{hatString_xtrs = paste(hat_xtrs_diff,'_hat',sep="")}

  #startString_shrd =  paste(start_shrd_diff,'_start',sep="")
  #startString_spcfc = paste(start_spcfc_diff,'_start',sep="")

  if(length(start_spcfc_diff)==0){startString_spcfc = start_spcfc_diff}else{startString_spcfc = paste(start_spcfc_diff,'_start',sep="")}
  if(length(start_shrd_diff)==0){startString_shrd = start_shrd_diff}else{startString_shrd = paste(start_shrd_diff,'_start',sep="")}

  #refString_shrd = paste(ref_shrd_diff,'_ref',sep="")
  if(length(ref_shrd_diff)==0){refString_shrd = ref_shrd_diff}else{refString_shrd = paste(ref_shrd_diff,'_ref',sep="")}
  #refString_spcfc = paste(ref_spcfc_diff,'_ref',sep="")
  if(length(ref_spcfc_diff)==0){refString_spcfc = ref_spcfc_diff}else{refString_spcfc = paste(ref_spcfc_diff,'_ref',sep="")}

  finalSelection=c(hatString_shrd,hatString_spcfc,hatString_xtrs,startString_shrd,startString_spcfc,refString_shrd,refString_spcfc)
  cat("this is the sorted final selection of bacteria\n")
  cat(sort(finalSelection),"\n")

  cat("is there a setdiff?\n")
  cat(length(setdiff(rownames(t(as.matrix(wSmat))),finalSelection)),"\n")
  cat(length(setdiff(finalSelection,rownames(t(as.matrix(wSmat))))),"\n")
  cat(setdiff(finalSelection,rownames(t(as.matrix(wSmat)))),"\n")
  inputData<- t(as.matrix(wSmat))[finalSelection,cmpds]
  #rm(wSmat)

  # DO I NEED THIS ?
  wstart_diff=wstart[which(names(wstart) %in% finalBactList)]
  wHat_diff=wHat[which(names(wHat) %in% finalBactList)]
  wref_diff=wref[which(names(wref) %in% finalBactList)]

  ############## cosine based dist CLUSTERING ############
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
  #View(cosine_similarity_mat)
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

  B<-stringr::str_split_fixed(rownames(inputData), "_",2)

  tmpVec2wRefBARPLOT.full<-tmpVec2wHatBARPLOT.full<-tmpVec2wStartBARPLOT.full<-rep(0,len=dim(inputData)[1])
  names(tmpVec2wRefBARPLOT.full)<-names(tmpVec2wHatBARPLOT.full)<-names(tmpVec2wStartBARPLOT.full)<-rownames(inputData)#

  tmpVec2wStartBARPLOT.full[which(B[,2]=="start")]<-wstart[B[which(B[,2]=="start"),1]]
  tmpVec2wHatBARPLOT.full[which(B[,2]=="hat")]<-wHat[B[which(B[,2]=="hat"),1]]
  tmpVec2wRefBARPLOT.full[which(B[,2]=="ref")]<-wref[B[which(B[,2]=="ref"),1]]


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
  #str(dstart)
  myDstart<-dstart[cmpds]

  #dHat<-as.vector(dHat)
  #names(dHat)<-names(dHat)
  myDhat<-dHat[cmpds]

  myDref<-as.vector(dref)
  names(myDref)<-dimnames(dref)[[1]]
  #names(dref)
  myDref<-myDref[cmpds]

  log10_myDstart<-log10forPlot(myDstart)
  log10_myDhat<-log10forPlot(myDhat)
  log10_myDref<-log10forPlot(myDref)

  log10_inputData<-log10forPlot(inputData)
  cat("apply col_fun to inputData\n")
  col_fun<-define_colFun(x=as.vector(log10_inputData))
  cat("apply col_fun to D vectors\n")
  col_fun_Dboth<-define_colFun(x=c(as.vector(log10_myDstart),as.vector(log10_myDhat),as.vector(log10_myDref)))

  ############################## generate COL ANNOTATION (METABOLITES OF THE METABOLIC POTENTIAL OF TWO MICROBIAL CONSORTIA, THE SOLUTION CONSORTIUM AND THE REFERENCE CONSORTIUM )

  ranges_bottom<-attr(col_fun,"breaks")
  column_ha_bottom=columnAnnotation("Dstart"=log10_myDstart,
                                    "Dhat"=log10_myDhat,
                                    "Dref"=log10_myDref,
                                    col = list("Dstart"= col_fun_Dboth,
                                               "Dhat" = col_fun_Dboth,
                                               "Dref" = col_fun_Dboth,
                                               simple_anno_size = unit(0.5, "cm")),
                                    annotation_legend_param = list(legend_direction = "vertical",
                                                                   legend_width = unit(2,   "cm"),
                                                                   at = seq(from=min(ranges_bottom),to=max(ranges_bottom)),
                                                                   labels = as.character(seq(from=min(ranges_bottom),to=max(ranges_bottom)))
                                    )
  )

  cat("creating labelcolor vector only case set no extras \n")

  labelcolors.row<-rep("white",nrow(log10_inputData))
  names(labelcolors.row)<-rownames(log10_inputData)
  labelcolors.row[hatString_shrd]<-"darkolivegreen3"
  labelcolors.row[hatString_spcfc]<- "blue"
  labelcolors.row[hatString_xtrs]<-"orange"
  labelcolors.row[startString_shrd]<-'darkgreen'
  labelcolors.row[startString_spcfc]<-'navy'
  labelcolors.row[refString_shrd]<-'limegreen'
  labelcolors.row[refString_spcfc]<-'violet'

  datareduced3plot<-log10_inputData
  rownames(datareduced3plot)<- paste0(as.vector(newNAMS[stringr::str_split_fixed(rownames(datareduced3plot), "_", 2)[,1]]),"_", stringr::str_split_fixed(rownames(datareduced3plot), "_", 2)[,2])

  newBothLabelsChemicals=paste(colnames(datareduced3plot),CHEMnamsKEGGCMPD[colnames(datareduced3plot)],sep = '_')
  colnames(datareduced3plot)<-newBothLabelsChemicals

  ranges<-attr(col_fun,"breaks")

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
                         fontsize = 6.5,    # 9.5
                         col =as.vector(labelcolors.row)#labelcolors.row#,
                         #fontface=names(ffaces.row)
    ),
    column_names_gp = gpar(#
      fontsize = 6.5,#8
      col = 'black'
    ),
    rect_gp = gpar(col = "black",lw=0.1),
    na_col = "grey70",
    show_row_names = TRUE,
    row_names_side="left",
    show_heatmap_legend = TRUE,
    column_names_rot = 45,
    left_annotation = row_ha,
    bottom_annotation  = column_ha_bottom,
    heatmap_height = unit(33, "cm") ,
    heatmap_legend_param = list(
      legend_direction = "vertical",
      legend_width = unit(6, "cm"),
      at = seq(from=min(ranges),to=max(ranges)),
      labels = as.character( seq(from=min(ranges),to=max(ranges))))
  )

  ######################## LASAGNA PLOT AIMED AT EXPLORING THE GOODNESS OF ALGORITHMIC SOLUTION FOR DISJOINT SETS OF BACTERIA,
  #ONE SET BEING SUBSET OF REFERENCE COMMUNITY, THE OTHER BEING THE ALGORITHMIC SOLUTION OF DECONVOLVE PROCEDURE;
  #THE CODE IN THIS R SCRIPT GENERATE A COMPLEX HEATMAP WITH CENTRAL HEATMAP, LATERAL BARPLOTS AND BOTTOM BARPLOTS;
  #AT THE BOTTOM OF THE HEATMAP THERE ARE TWO BARPLOTS SHOWING ESTIMATED METABOLOME DERIVED FROM ALGORITHMIC SELECTION
  #OF DIGITAL BACTERIA IN PROVIDED DICTIONARY BACTERIA SELECTION CAN BE INSPECT TOGETHER WITH BACTERIA BELONGING
  #TO SET OF REFERENCE MICROBIAL COMMUNITY SO THAT THE USER CAN COMPARE HOW CLOSE OR FAR IS
  #THE OUTPUTTED COMMUNITY RESPECT THE REFERENCE;
  #IN THIS VISUALIZATION OUTPUTTE BACTERIA SET IS A disjoint BACTERIA SET RESPECT MICROBIAL SET CONSTITUTING
  #THE REFERENCE COMMUNITY; THE VALUES OF THE HEATMAP ARE DERIVED FROM PRMT METABOLITE SCORES  MULTIPLIED BY PROCEDURE OUTPUTTED weights;
  #PRMT SCORES ARE AN ENCODING USED TO DERIVE DIGITAL MICROBES AS DICTIONARY OF SINGLE MICROBE METABOLIC POTENTIAL COLLECTION

  ############################## ROW LABELS COLOR AND FONT#####################################################

  return(hmD)

#}


## ----toy examples---------------codechunkLabel:  ----------------------------------------------
## ----old chunk of code -----------codechunkLabel:  --------------------------------------------

# ----final omments-------------------------------------------------------------
#we introduce the concept of

