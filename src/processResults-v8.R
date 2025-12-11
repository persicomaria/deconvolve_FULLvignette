# inspecting bacterial contribution to metabolic profile

# deconvoluteRes - a result of the deconvoluteMAIN function
# Smat           - the S matrix used in the deconvoluteMAIN function
# chemNams       - a named vector of chemical names, with vector names representing the codes of chemicals
# bactNams       - a named vector of bacterial names, with vector names representing the codes of chemicals
# bact           - the ID of the bacterium of interest

#load("./Data/Smat_reverseA.rda")
#deconvoluteRes= deconvoluteMAINResultScenario_ReverseA_checkStochastic[[heaString]]

inspectBactContr<-function(bact, deconvoluteRes, Smat, bactNams, chemNams)
{
  dRef  <- deconvoluteRes$dRef
  dHat  <- deconvoluteRes$dHat
  wHat  <- deconvoluteRes$wHat
  
  if(length(setdiff(names(wHat), colnames(Smat)))>0){stop("S matrix does not comprise all the bacteria used in the estimated wHat. This happens if S matrix does not correspond to the one that was used in the deconvoluteMAIN function!")}
  
  # creaging Smat weighted by wHat
  SmatWhat<-t(t(Smat[,names(wHat)])*wHat)
  #names(SmatWhat)<-paste0(names(wHat),"_hat")
  Sweighted_cats<-t(apply(SmatWhat,1,function(x) tapply(x, factor(as.character(sign(x)), levels=c("-1","0","1")), sum)))[,c(1,3)]
  Sweighted_cats[which(is.na(Sweighted_cats))]<-0

  Sweighted_cats<-cbind(Sweighted_cats, cbind(SmatWhat[,bact]))
  bact_wD<-cbind(SmatWhat[,bact]) #individual bacterial contribution in wHat
  prop_diff<-bact_wD[rownames(dHat),]/apply(Sweighted_cats[rownames(dHat),],1,function(x) x[as.character(sign(x[3]))])

  colnames(Sweighted_cats)<-c("consumed_in_wHat","produced_in_wHat", "bact_contribution")
  
  diff_fin_tab<-data.frame(cmpds=rownames(dHat), 
                           nams=chemNams[rownames(dHat)], 
                           Sweighted_cats[rownames(dHat),],
                           type=c("consumed","none","produced")[sign(bact_wD[rownames(dHat),])+2], 
                           prop_diff=prop_diff)
  
  return(diff_fin_tab)
}

# this function performs processing of the results of the deconvoluteMAIN function and prepares the necessary objects that are used in many subsequent functions for visualization or analysis
# individual level
 
processResults<-function(deconvoluteRes, Smat, bactNams=NULL, chemNams=NULL)
{
  #deconvoluteRes <- deconvoluteMAINResultScenario_ReverseB[[heaString]]$resnoOMP
  wHat=as.vector(deconvoluteRes$wHat)
  names(wHat)<-names(deconvoluteRes$wHat)
  wStart=deconvoluteRes$wStart
  wRef=deconvoluteRes$wRef
  
  dRef=deconvoluteRes$dRef
  dHat=deconvoluteRes$dHat
  dStart=deconvoluteRes$dStart
  
  start_shrd=deconvoluteRes$shrd
  start_spcfc=deconvoluteRes$case.spcfc
  
  hat_shrd=deconvoluteRes$shrd
  hat_spcfc=deconvoluteRes$case.spcfc
  hat_xtrs=deconvoluteRes$xtrs
  
  ref_shrd=deconvoluteRes$shrd
  ref_spcfc=deconvoluteRes$ref.spcfc

  if(!is.matrix(Smat)){Smat<-as.matrix(Smat)}
  
  # check if the Smatrix provided is th one that was used for deconvolution
  
  if(sum(round(as.numeric(Smat[,names(wHat)]%*%wHat))==round(dHat))!=length(dHat)){stop("The S matrix you provided is not identical to the one you used for deconvolveMAIN!")}
  if(sum(round(as.numeric(Smat[,names(wStart)]%*%wStart))==round(dStart))!=length(dStart)){stop("The S matrix you provided is not identical to the one you used for deconvolveMAIN!")}
  if(sum(round(as.numeric(Smat[,names(wRef)]%*%wRef),5)==round(dRef,5))!=length(dRef)){stop("The S matrix you provided is not identical to the one you used for deconvolveMAIN!")}
  cat("check done\n")
  # computing SmatW matrix
  SmatWhat<-t(t(Smat[,names(wHat)])*wHat)
  #SmatWhat<-t(t(Smat[,names(wHat)])*wHat)
  colnames(SmatWhat)<-paste0(names(wHat),"_hat")
  
  SmatStart<-t(t(Smat[,names(wStart)])*wStart)
  colnames(SmatStart)<-paste0(names(wStart),"_start")
  
  SmatRef<-t(t(Smat[,names(wRef)])*wRef)
  colnames(SmatRef)<-paste0(names(wRef),"_ref")

  wSmatTmp<-cbind(SmatStart, SmatWhat, SmatRef)
  
  subgroups<-c(rep('hat_shrd',len=length(hat_shrd)),
               rep('hat_spcfc',len=length(hat_spcfc)),
               rep('start_shrd',len=length(start_shrd)),
               rep('start_spcfc',len=length(start_spcfc)),
               rep('ref_shrd',len=length(ref_shrd)),
               rep('ref_spcfc',len=length(ref_spcfc)))
  
  names(subgroups)<-c(paste0(hat_shrd,"_hat"),
                      paste0(hat_spcfc,"_hat"),
                      paste0(start_shrd,"_start"),
                      paste0(start_spcfc,"_start"),
                      paste0(ref_shrd,"_ref"),
                      paste0(ref_spcfc,"_ref"))
  
  if(length(hat_xtrs)>0){
    tmp<-c(rep('hat_xtrs',len=length(hat_xtrs))); 
    names(tmp)<-paste0(hat_xtrs,"_hat");
    subgroups<-c(subgroups,tmp)}
  
  wSmat<-wSmatTmp[,names(subgroups)]
  rm(wSmatTmp)
  
  #1 do pca on swmat and store res in pcaRes
  cat("do pca\n")
  mymetadata=data.frame('subgroups'=as.vector(subgroups))
  rownames(mymetadata)<-colnames(wSmat) #rownames(NEWdataDvectors)
  #head(mymetadata)
  pcadata <-as.matrix(wSmat) 
  #pcadata <- pcadata[which(rowSums(pcadata)!=0),]
  #-- removing the lower 10% of variables based on variance
  
  pcatoolsRes<- PCAtools::pca(pcadata, metadata = mymetadata, removeVar = 0.1)
  
  loadings <- getLoadings(pcatoolsRes)
  
  # Extract loadings for PC1, PC2, and PC3
  PC1_loadings <- abs(loadings$PC1)
  PC2_loadings <- abs(loadings$PC2)
  PC3_loadings <- abs(loadings$PC3)
  
  # Get the indices that meet the conditions for each principal component
  indices_PC1 <- which(PC1_loadings > 0.1)
  indices_PC2 <- which(PC2_loadings > 0.1)
  indices_PC3 <- which(PC3_loadings > 0.1)
  
  # Combine the indices using union
  combined_indices <- union(indices_PC1, union(indices_PC2, indices_PC3))
  
  # Get the row names that correspond to the combined indices
  final_variables_cmpds <- rownames(loadings)[combined_indices]
  #PCAbacteria_allcmpdFromPCsLdgs[[heaString]] <-final_variables
  #2 define bactList(based on changes in pc1 scores )
  
  #3 defining bacteria exceeding threshold 
  
  #bactContr<-list()
  #for (i in names(wHat))
  #{
    #bactContr[[paste0("ID_",i)]]<-inspectBactContr(bact=i, deconvoluteRes, Smat, bactNams, chemNams)
  #} 
  
  #@
  
  # THIS IS REQUIRED BECAUSE EXTRAS WERE NOT IN WSTART BY DEFINITION OF EXTRAS
  if(!is.null(hat_xtrs)){
    wstart.updated=c(as.vector(wStart),rep(0,len=length(hat_xtrs)))
    names(wstart.updated)<-c(names(wStart),hat_xtrs)
  }else{wstart.updated<-wStart}
  
  #defining bacteria exceeding threshold and in the bactList
  thresh=2.5
  
  #length(names(wHat)[abs(wHat - wstart.updated) >= thresh])
  #11
  #intersect(names(wHat)[abs(wHat - wstart.updated) >= thresh],as.vector(newNAMSinv[my_sel]))
  # 10 in hea11
  bactList=NULL
  cat("this is the union of two filters one based on changes in pc1 scores, the other based on filtering out not changing enough bacteria in start community of case, thres is: ",thresh,"\n")
  #bactList<-my_sel
  finalBactList=union(names(wHat)[abs(wHat - wstart.updated) >= thresh],bactList)
  #length(finalBactList)
  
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
  if(length(hat_xtrs_diff)==0){hatString_xtrs = hat_xtrs_diff}else{hatString_xtrs = paste(hat_xtrs_diff,'_hat',sep="")}
  
  startString_shrd =  paste(start_shrd_diff,'_start',sep="")
  startString_spcfc = paste(start_spcfc_diff,'_start',sep="")
  
  refString_shrd = paste(ref_shrd_diff,'_ref',sep="")
  #refString_spcfc = paste(ref_spcfc_diff,'_ref',sep="") 
  if(length(ref_spcfc_diff)==0){refString_spcfc = ref_spcfc_diff}else{refString_spcfc = paste(ref_spcfc_diff,'_ref',sep="")}
  
  finalSelection=c(hatString_shrd,hatString_spcfc,hatString_xtrs,startString_shrd,startString_spcfc,refString_shrd,refString_spcfc)
  cat(sort(finalSelection),"\n")
  
  
  #@
  
  
  return(list(wSmat=wSmat, subgroups,finalSelection,pcatoolsRes,final_variables_cmpds))# bactContr=bactContr finalSelectionIndiList
  #return(wSmat=wSmat)
}

heaString<-"hea3"
load("./Data/Smat_reverseA.rda")
load("deconvoluteMAINResultScenario_ReverseA.rdata")
deconvoluteRes <- deconvoluteMAINResultScenario_ReverseA[[heaString]]$resnoOMP
Smat <- S_reverseA
load("./Data/CHEMnamsKEGGCMPDwithGlycansWithInv.rda")
chemNams <- CHEMnamsKEGGCMPD
load("./Data/newNAMSandINVnams.updated.rda")
bactNams <- newNAMS

#res=list()
#res<- processResults(deconvoluteRes, Smat, bactNams, chemNams)
#bactContr_tab<-data.frame(lapply(res$bactContr, function(x) x$prop_diff))
#rownames(bactContr_tab)<-rownames(res$bactContr[[1]])
#View(bactContr_tab)
#save(res, file="./Data/result_processResults_hea3.MP.rdata")


load("./Data/Smat_reverseB.rda")
Smat<-S_reverseB
dim(Smat)
# [1] 3578  317

#load("deconvoluteMAINResultScenario_ReverseB.rdata")
#deconvoluteResRevB<-deconvoluteMAINResultScenario_ReverseB

names(deconvoluteResRevB)
#[1] "hea1"  "hea2" .... [1] "hea31"  "hea32" 
dataForPlots=list()
wSmatList=list()

subgroupsList=list()

finalSelectionIndiList=list()

pcatoolsRes=list()
PCAbacteria_cmpdFromPCsLdgs=list()

#load("swmatPCA_bacteria_allcmpdFromPCsLdgs_reverseB_OMPyes.rda")

for (i in 1:32){
  heaString=paste('hea',i,sep="")
  cat(heaString,"\n")
  
dataForPlots[[heaString]]<-list()
wSmatList[[heaString]]=list()
subgroupsList[[heaString]]=list()
finalSelectionIndiList[[heaString]]<-list()

pcatoolsRes[[heaString]]=list()
PCAbacteria_cmpdFromPCsLdgs[[heaString]]=list()
#deconvoluteResRevB[[heaString]]$resOMP

dataForPlots[[heaString]]<-processResults(deconvoluteResRevB[[heaString]]$resnoOMP, Smat, NULL, NULL)
wSmatList[[heaString]]<-dataForPlots[[heaString]][[1]]
subgroupsList[[heaString]]<-dataForPlots[[heaString]][[2]]
finalSelectionIndiList[[heaString]]<-dataForPlots[[heaString]][[3]]
pcatoolsRes[[heaString]]<-dataForPlots[[heaString]][[4]]
PCAbacteria_cmpdFromPCsLdgs[[heaString]]<-dataForPlots[[heaString]][[5]]
}
#@
#heaString=paste('hea',i,sep="")
# CHECK



bacteria_final<-c()
#PCAbacteria_allcmpdFromPCsLdgs=list()
cmpds_final<-c()
for (i in 1:32){
  #cat(i,"\n")
  heaString=paste('hea',i,sep="")
  cat(heaString,"\n")
  
  bacteria_final=unique(c(bacteria_final,dataForPlots[[heaString]][[3]]))
  #cmpds_final<-unique(unlist(lapply(wSmatList, function(x) rownames(x)[idx]) )) #[rownames(x) %in% PCAbacteria_allcmpdFromPCsLdgs[[heaString]] ])))                                                                  ]))))
  cmpds_final<-unique(c(cmpds_final, dataForPlots[[heaString]][[5]] ))
  
  #bacteria_final<-unique(unlist(lapply(wSmatList, function(x) colnames(x) )))

}
final_matrix<-matrix(0, nrow=length(cmpds_final), ncol=length(bacteria_final))
colnames(final_matrix)<-bacteria_final
rownames(final_matrix)<-cmpds_final

for (i in names(dataForPlots))
{
  #cmpds_final<-unique(unlist(lapply(list_select, function(x) rownames(x[[as.character(thresh)]]))))
  #bacteria_final<-unique(unlist(lapply(list_select, function(x) colnames(x[[as.character(thresh)]]))))
  
  j<-dataForPlots[[i]][[5]] #rownames(dataForPlots[[i]][[1]][,]) #cmpds
  #cat(j)
  k<-dataForPlots[[i]][[3]] #colnames(dataForPlots[[i]][[1]]) #bacteria
  final_matrix[j,k]<-final_matrix[j,k]+1
}# end for i


  library(lsa)
  library(circlize)
  library(dendextend)
  library(ComplexHeatmap)
source("./src/chmCore.R") 
source("./src/colorRampEVA.R")

tmp_final_toplot<-final_matrix/length(dataForPlots)
final_toplot<-tmp_final_toplot
final_toplot[tmp_final_toplot<0.25]<-0

final_toplot_FINAL<-final_toplot[which(rowSums(final_toplot)>0),which(colSums(final_toplot)>0)]
rownames(final_toplot_FINAL)<-CHEMnamsKEGGCMPD[rownames(final_toplot_FINAL)]
a<-stringr::str_split_fixed(colnames(final_toplot_FINAL),"_",2)
colnames(final_toplot_FINAL)<-paste0(newNAMS[a[,1]], "_",a[,2])

pdf("final_toplot_FINAL.pdf", width=70, height=15)
heatmap.2(final_toplot_FINAL, trace="none", col=colorRampPalette( c("white","grey","gold","orange","violetred1","magenta","brown"))(25), margins = c(22,22), cexCol = 1.2, cexRow = 1.5)
dev.off()

colorsFun=colorRampPalette( c("white","grey","gold","orange","violetred1","magenta","brown"))
define_colFun<-function(x)
{
  refN<-ceiling(max(abs(range(x))))
  breakN=seq.int(-refN, refN, length.out=8)
  col_fun = colorRampEVA(breakN,colorsFun(7))
  return(col_fun)
}

col_fun<-define_colFun(x=as.vector(final_toplot_FINAL))

hmD<-Heatmap(matrix = final_toplot_FINAL,
             col=col_fun,
             
             row_dend_side = "left",
             row_dend_width = unit(6, "cm"),
             show_row_dend = TRUE,
             row_dend_reorder = F,
             
             show_column_dend=TRUE,
             
             column_split =  a[,2],
             row_gap = unit(3, "mm"), column_gap = unit(3, "mm"), border = TRUE,
             column_dend_reorder = FALSE,
             row_names_gp = gpar( fontfamily="sans",#
                                  fontsize = 9.5  #
             ),
             
             column_names_gp = gpar(#
               fontsize = 8,
               col = 'black'
             ),
             
             rect_gp = gpar(col = "black",lw=0.1),
             na_col = "grey70",
             
             
             show_row_names = TRUE,
             
             row_names_side="left",
             
             
             column_names_rot = 45
             
             
)



pdf("finalCohortLevel_reverseB_toplot_FINAL.pdf", width=70, height=15)
plot(hmD)
dev.off()












