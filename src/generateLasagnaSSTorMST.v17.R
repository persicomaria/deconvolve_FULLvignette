generateLasagnaFromWSmat = function(

# visualization of the results for cvx based algoritmic procedure
# the user can visualize the results by inspecting lateral and bottom barplots accompanying the core central heatmap where WS values are color coded
# this enables to evaluate how good are the weights provided by cvx based algoritmic procedure in approaching the d reference vector (bar at bottom)
# with a zooming on the values for PRMT metabolite scores at the level of single selected specis
# (lateral bar plot and color coded values inside the cell of the heatmap)
# STS (single pair target source datasets); in workflow MST (multiple pairs target source datasets), we want to generate plots representative of a cohort where
#chances are to have individuals have bacteria set in common;also in case of STS (single pair target source datasets)
                                    #Dsj_OR_Ovl_OR_Both,

                                    indiIDstring,#

                                    ExtraSpeciesSet,

                                    WSmat1,# it is generated inside main script with cbind(SmatTarget,SmatSource)
                                    #WSmat2,
                                    hat_shrd,# disjoint set for bacteria belonging to REF COMMUNITY only
                                    hat_spcfc,# disjoint set for bacteria belonging to SOURCE COMMUNITY only
                                    hat_xtrs, # NULL or overlap set of bacteria that have been detected both in REF COMMUNITY and SOURCE COMMUNITY
                                    
                                    start_shrd,
                                    start_spcfc,
                                    start_xtrs,
                                    
                                    ref_shrd,
                                    ref_spcfc,
                                    
                                    wstart,
                                    wHat,
                                    wRef,
                                    
                                    dstart,
                                    dref,
                                    dhat,
                                    cmpdsSet,#Disj,
                                    #cmpdsSetOvl,
                                    
                                    nClBact,
                                    nClCPDS )
{
  
  
  
  out.list=list()
  out.list[[indiIDstring]]=list()
  
  library("ComplexHeatmap")
  "%w/o%" <- function(x, y) x[!x %in% y] #--  x without y
  source("./src/heatmapDisjointBacteriaSet.R") 
  #source("./src/heatmapOvlBacteriaSet.R") # this did not work so I have embedded in this function !!!
  
  load("./Data/NAMSandNAMSinv.updated.rda")
  
  stopifnot(length(cmpdsSetDisj)>=4)
  #stopifnot(length(cmpdsSetOvl)>=4)
  
  #define color functions
  define_colFun<-function(x)
  {
    refN<-ceiling(max(abs(range(x))))
    breakN=seq.int(-refN, refN, length.out=13)
    #col_fun = colorRamp2(breakN,colorRampPalette( c("navy","blue","aquamarine","lightblue","#F8F8F8","white","lightyellow","yellow","orange","violetred1","magenta"))(11))
    #col_fun = colorRamp2(breakN,colorRampPalette( c("navy","blue","aquamarine","lightblue","#F8F8F8","grey40","white","brown","lightyellow","yellow","orange","violetred1","magenta"))(13))
    #col_fun = colorRamp2(breakN,colorRampPalette( c("navy","blue","aquamarine","green","grey80","grey50","grey10","magenta","violetred1","brown","orange","gold","yellow"))(13))
    
    col_fun = colorRamp2(breakN,colorRampPalette( c("navy","blue","aquamarine","green","grey80","grey50","white","magenta","violetred1","brown","orange","gold","yellow"))(13))
    #col_final<-col_fun(seq(-100,100, by=5))
    #col_final[21]<-"white"
    #plot(seq(-100,100, by=5), pch=15, cex=2, col=col_final)
    
    #col_final<-col_fun(breakN)
    #col_final[7]<-"white"
    return(col_fun)
    #return(col_final)
  }
  
  inputData.1<-t(as.matrix(WSmat1)) ##### Dsj contains setA from ref (diseaseIndi), setB from hea plus extras  ### after transposing
  ############################ compounds are in col names ,
  ############################ species as rownames
  
  
  ############## CLUSTERING ############
  bacteria.clust=hclust(dist(inputData.1))
  cat("clustering fro disjoint set\n")
  dend = as.dendrogram(bacteria.clust)
  dend = color_branches(dend, k = nClBact)  
  
  
  datareduced2plot=inputData.1[,cmpdsSetDisj]
  rownames(datareduced2plot)<-newNAMS[rownames(inputData.1)]
  
  #cmpdsSet=allcmpdfFromPCsLdgs[[heaString]] #@
  cmpds.clust=hclust(dist(t(datareduced2plot)))
  
  dendcpd = as.dendrogram(cmpds.clust)
  dendcpd = color_branches(dendcpd, k = nClCPDS)
  
  
  
  ##################### associating Dref values to colors #################################
  # check if compounds names are associated to PRMT scores
  myDref<-dref[cmpdsSetDisj]
  myDhat<-dhat[cmpdsSetDisj]
  
  col_fun <-define_colFun(x=as.vector(datareduced2plot))
  col_fun_Dboth<-define_colFun(x=c(as.vector(myDref),as.vector(myDhat)))
  
  
  ############################## generate COL ANNOTATION (METABOLITES OF THE METABOLIC POTENTIAL OF TWO MICROBIAL CONSORTIA, THE SOLUTION CONSORTIUM AND THE REFERENCE CONSORTIUM )
  column_ha_bottom=columnAnnotation("Dref"=myDref,
                                    "Dhat"=myDhat,
                                    
                                    col = list("Dhat" = col_fun_Dboth,
                                               "Dref" = col_fun_Dboth,
                                               simple_anno_size = unit(0.5, "cm"),
                                               annotation_legend_param = list(legend_direction = "vertical",
                                                                              legend_width = unit(2,   "cm") )
                                    )
  )
  
  if (is.null(ExtraSpeciesSet)) {
    
    
    labelcolors.row=rownames(datareduced2plot)
    #names(labelcolors.row)[which(rownames(inputData.1) %in% setA)]<-"darkgreen" # the color for reference
    #names(labelcolors.row)[which(rownames(inputData.1) %in% setB)]<-"brown4"
    
    
    names(labelcolors.row)[which(rownames(datareduced2plot) %in% hat_shrd)]<- "darkolivegreen3"
    #hat_intxtrs = 'gold3',
    names(labelcolors.row)[which(rownames(datareduced2plot) %in% hat_spcfc)] <- 'blue'
    
    #names(labelcolors.row)[which(rownames(datareduced2plot) %in% hat_xtrs)] <- 'orange'
    
    names(labelcolors.row)[which(rownames(datareduced2plot) %in% start_shrd)] <- 'darkgreen'
    #start_intxtrs='salmon',
    names(labelcolors.row)[which(rownames(datareduced2plot) %in% start_spcfc)] <- 'navy'
    
    #names(labelcolors.row)[which(rownames(datareduced2plot) %in% start_xtrs)] <- 'gray40' #they were set to zeros when the procedure starts
    
    names(labelcolors.row)[which(rownames(datareduced2plot) %in% ref_shrd)] <- 'lightgreen'
    #ref_intxtrs='gold',
    names(labelcolors.row)[which(rownames(datareduced2plot) %in% ref_spcfc)] <- 'violet'
    
    
    
  } else if(!is.null(ExtraSpeciesSet)){
    
    
    labelcolors.row=rownames(datareduced2plot)
    #names(labelcolors.row)[which(rownames(inputData.1) %in% setA)]<-"darkgreen" # the color for reference
    #names(labelcolors.row)[which(rownames(inputData.1) %in% setB)]<-"brown4"
    
    
    names(labelcolors.row)[which(rownames(datareduced2plot) %in% hat_shrd)]<- "darkolivegreen3"
    #hat_intxtrs = 'gold3',
    names(labelcolors.row)[which(rownames(datareduced2plot) %in% hat_spcfc)] <- 'blue'
    
    names(labelcolors.row)[which(rownames(datareduced2plot) %in% hat_xtrs)] <- 'orange'
    
    names(labelcolors.row)[which(rownames(datareduced2plot) %in% start_shrd)] <- 'darkgreen'
    #start_intxtrs='salmon',
    names(labelcolors.row)[which(rownames(datareduced2plot) %in% start_spcfc)] <- 'navy'
    names(labelcolors.row)[which(rownames(datareduced2plot) %in% start_xtrs)] <- 'gray40' #they were set to zeros when the procedure starts
    
    names(labelcolors.row)[which(rownames(datareduced2plot) %in% ref_shrd)] <- 'lightgreen'
    #ref_intxtrs='gold',
    names(labelcolors.row)[which(rownames(datareduced2plot) %in% ref_spcfc)] <- 'violet'
    
    #@
    tmpVec2wHatBARPLOT=rep(0,len=dim(datareduced2plot)[1])#length(all.uni)) #
    names(tmpVec2wHatBARPLOT)<-rownames(datareduced2plot)
    #names(tmpVec2wHatBARPLOT)<-rownames(datareduced2plot)[)]#@rownames(inputData.1)
    idx=grep('hat_',rownames(datareduced2plot))
             
    #cat("len of relevant matches for wHat solution restricted to disjoint set part is: ",length(idxSourceSpec),"\n")
    newnams=stringr::str_split_fixed(c(hat_shrd,hat_spcfc,hat_xtrs), "_", 2)
    
    tmpVec2wHatBARPLOT[idx] <- wHat[which(names(wHat) %in% newnams))] #as.vector(wHatWithoutCommon)
    cat("len of relevant matches for wHat solution restricted to disjoint set part is: ",length(which(names(wHat) %in% unique(c(setB,ExperimentWithExtra)))),"\n")
    #wHat.sorted$x[1:8]
    #411479    435590   1123263    657317   1278306    592028    657322    471875 
    #19.467746 17.735722 11.442000  9.779035  8.231637  5.743819  4.865754  3.761710 
    
    tmpVec2wRefBarplot=rep(0,len=length(all.uni)) # remeber that in this code the ref is the PATIENT
    names(tmpVec2wRefBarplot)<-rownames(inputData.1)[!duplicated(rownames(inputData.1))]
    #wRef = deconvolveResultScenario1_Reverse[[heaString]][["wref"]] #@
    
    #names.wRefWithoutCommon=names(wRef) %w/o% setC #--  x without y
    #wRefWithoutCommon=wRef[names.wRefWithoutCommon]
    
    idxRefSpec<-which(names(tmpVec2wRefBarplot) %in% setA ) #names(wRefWithoutCommon))
    tmpVec2wRefBarplot[idxRefSpec] <- wRef[names(wRef) %in% setA] #wRefWithoutCommon
    
    #@
    
    tmpVec2wRefBarplot
    
    tmpVec2wHatBARPLOT
    
    tmpVec2wstartBARPLOT
    
}
 
  
  row_ha = rowAnnotation(foo = anno_empty(border = TRUE),
                         "wRefPat" = anno_barplot(tmpVec2wRefBarplot,
                                                  which = "row",
                                                  height = 10, 
                                                  gp=gpar(fill=rep("green",len=length(tmpVec2wRefBarplot)))
                         ),
                         "wHatHeaPert" = anno_barplot(tmpVec2wHatBARPLOT, which = "row",
                                                      height = 10,
                                                      gp=gpar(fill=rep("brown",len=length(tmpVec2wHatBARPLOT)))
                         ),"wstartHea" = anno_barplot(tmpVec2wstartBARPLOT, which = "row",
                                                        height = 10,
                                                        gp=gpar(fill=rep("brown",len=length(tmpVec2wstartBARPLOT)))
                         )
                         
                         
                         
  )
  
  
  
######################## LASAGNA PLOT AIMED AT EXPLORING THE GOODNESS OF ALGORITHMIC SOLUTION FOR DISJOINT SETS OF BACTERIA, ONE SET BEING SUBSET OF REFERENCE COMMUNITY, THE OTHER BEING THE ALGORITHMIC SOLUTION OF DECONVOLVE PROCEDURE; THE CODE IN THIS R SCRIPT GENERATE A COMPLEX HEATMAP WITH CENTRAL HEATMAP, LATERAL BARPLOTS AND BOTTOM BARPLOTS; AT THE BOTTOM OF THE HEATMAP THERE ARE TWO BARPLOTS SHOWING ESTIMATED METABOLOME DERIVED FROM ALGORITHMIC SELECTION OF DIGITAL BACTERIA IN PROVIDED DICTIONARY BACTERIA SELECTION CAN BE INSPECT TOGETHER WITH BACTERIA BELONGING TO SET OF REFERENCE MICROBIAL COMMUNITY SO THAT THE USER CAN COMPARE HOW CLOSE OR FAR IS THE OUTPUTTED COMMUNITY RESPECT THE REFERENCE; IN THIS VISUALIZATION OUTPUTTE BACTERIA SET IS A disjoint BACTERIA SET RESPECT MICROBIAL SET CONSTITUTING THE REFERENCE COMMUNITY; THE VALUES OF THE HEATMAP ARE DERIVED FROM PRMT METABOLITE SCORES  MULTIPLIED BY PROCEDURE OUTPUTTED weights; PRMT SCORES ARE AN ENCODING USED TO DERIVE DIGITAL MICROBES AS DICTIONARY OF SINGLE MICROBE METABOLIC POTENTIAL COLLECTION


############################## ROW LABELS COLOR AND FONT#####################################################


}


################## generate row ANNOTATION (bacteria )
 #@




cat("calling hm function for disjoint set\n")

hm.disj<-heatmapDisjointBacteriaSet(
  indiIDstring,
  datareduced2plot,
  col_fun,
  dend,
  dendcpd,
  labelcolors.row,
  #ffaces.row,
  row_ha,
  column_ha_bottom,
  
  nClBact,
  nClCPDS
  )

#draw(hm.disj)
#hm.dsj2rda<- grid.grabExpr(draw(hm.disj,
 #                              heatmap_legend_side="bottom",
  #                             annotation_legend_side="bottom",
   #                            legend_grouping = "original")
    #                      )
#fnDsj=paste('hm.dsj2rda_', indiIDstring,'.rda',sep="")
#save(hm.dsj2rda,file=fnDsj)

out.list[[indiIDstring]][["disj"]]=list()
out.list[[indiIDstring]][["disj"]]<-hm.disj

fileName=paste('LASAGNAPLOT.DISJ_', indiIDstring,'.pdf',sep="")
pdf(fileName, width =20, height=26)
#return(list( hm.disj, )
  plot(hm.disj)
dev.off()

#}else if(Dsj_OR_Ovl_OR_Both=='Ovl' || Dsj_OR_Ovl_OR_Both =='Both'){

############################### if there is an overlap set when comparing target community bacteria's set with source community set
if(length(setC)>0){
UNIWSmat2<-all.uni2<-unique(colnames(WSmat2)) 
#UNIWSmat2=colnames(WSmat2)[!duplicated(colnames(WSmat2))]
WSmatOvlTargetSource= WSmat2[,UNIWSmat2]#WSmat[,c(paste0('ref_',setC),colnames(setC))]
#dim(WSmatOvlTargetSource)
inputData.2<-t(as.matrix(WSmatOvlTargetSource)) ######## after transposing
#dim(inputData.2)
############################ compounds are in col names ,
############################ species as rownames
############## CLUSTERING ############

cat("clustering for overlap set\n")
bacteria.clust=hclust(dist(inputData.2))
dend2 = as.dendrogram(bacteria.clust)
dend2 = color_branches(dend2, k = nClBact)

############################## ROW LABELS COLOR AND FONT#####################################################
  setCref=paste0('ref_',setC)
  
  ffaces.row=rownames(inputData.2)#
  # rownames(inputData.2)
  #[1] "ref_457424" 
  #[37] "ref_2585118"     "ref_658087"      "457424"
  #[73] "649757"
  names(ffaces.row)[which(rownames(inputData.2) %in% setC)]<-"plain" #
  names(ffaces.row)[which(rownames(inputData.2) %in% setCref)]<-"bold.italic" #

  labelcolors.row=rownames(inputData.2)
  names(labelcolors.row)[which(rownames(inputData.2) %in% setC)]<-"darkgreen" # the color for reference
  names(labelcolors.row)[which(rownames(inputData.2) %in% setCref)]<-"lightgreen"

  ################## generate row ANNOTATION (bacteria )
  #all.uni2=unique(colnames(WSmat2)
  tmpVec2wHatBARPLOT=rep(0,len=length(UNIWSmat2))
  names(tmpVec2wHatBARPLOT)<-c( setCref,setC) #rownames(inputData.2)
  
  idxSourceSpec<-which(names(tmpVec2wHatBARPLOT) %in% setC)
  
  cat(length(idxSourceSpec),"\n")
  
  tmpVec2wHatBARPLOT[idxSourceSpec] <- wHat[which(names(wHat) %in% setC)]
  
  cat(length(which(names(wHat) %in% setC)),"\n")
  
  tmpVec2wRefBarplot=rep(0,len=length(UNIWSmat2))
  names(tmpVec2wRefBarplot)<-c( setCref,setC) #rownames(inputData.2)

  idxRefSpec<-which(names(tmpVec2wRefBarplot) %in% setCref)
  
  cat(length(idxRefSpec),"\n")
  
  tmpVec2wRefBarplot[idxRefSpec] <- as.vector(wRef[which(names(wRef) %in% setC)])
  
  cat(length(which(names(wRef) %in% setC)),"\n")
  
  row_ha = rowAnnotation(foo = anno_empty(border = TRUE),
                         "wRef" = anno_barplot(tmpVec2wRefBarplot,
                                                  which = "row",
                                                  height = 10,
                                                  gp=gpar(fill=rep("green",len=length(tmpVec2wRefBarplot)))
                         ),
                         "wHat" = anno_barplot(tmpVec2wHatBARPLOT, which = "row",
                                                height = 10,
                                                gp=gpar(fill=rep("brown",len=length(tmpVec2wHatBARPLOT)))
                         )
  )

  
  ##################### associating Dref values to colors #################################
  # check if compounds names are associated to PRMT scores
  myDref<-dref[cmpdsSetOvl]
  myDhat<-dhat[cmpdsSetOvl]
  
  datareduced2plotForOvl=inputData.2[UNIWSmat2,cmpdsSetOvl]
  idx=grep('ref_',rownames(datareduced2plotForOvl))
  rownames(datareduced2plotForOvl)[idx]<-newNAMS[setC]
  rownames(datareduced2plotForOvl)[idx]<-paste0('ref_',rownames(datareduced2plotForOvl)[idx])
  rownames(datareduced2plotForOvl)[-idx]<-newNAMS[setC]
  
  col_fun <-define_colFun(x=as.vector(datareduced2plotForOvl))
  col_fun_Dboth<-define_colFun(x=c(as.vector(myDref),as.vector(myDhat)))
  
  ##############################
  column_ha_bottom=columnAnnotation("Dref"=myDref,
                                    "Dhat"=myDhat,
                                    
                                    col = list("Dhat" = col_fun_Dboth,
                                               "Dref" = col_fun_Dboth,
                                               simple_anno_size = unit(0.5, "cm"),
                                               annotation_legend_param = list(legend_direction = "vertical",
                                                                              legend_width = unit(2,   "cm") )
                                    )
  )
  

  
  ############## CLUSTERING ############
  cmpds.clust2=hclust(dist(t(inputData.2[,cmpdsSetOvl])))
  dendcpd2 = as.dendrogram(cmpds.clust2)
  dendcpd2 = color_branches(dendcpd2, k = nClCPDS)
  
  #dim(datareduced2plotForOvl)# 74 27
  #View(datareduced2plotForOvl) 
  
  hm.Ovl<-Heatmap(  datareduced2plotForOvl,
                 name=indiIDstring,
                 col=col_fun,
                 #na_col = "black",
                 
                 cluster_rows=dend2,#we use the order provided by hclust
                 row_split = nClBact,
                 show_row_dend=FALSE,
                 row_dend_side = "left",
                 row_dend_width = unit(6, "cm"),
                 
                 row_dend_reorder = F,
                 
                 show_column_dend=FALSE,
                 cluster_columns=dendcpd2,
                 column_split = nClCPDS,
                 row_gap = unit(3, "mm"), column_gap = unit(3, "mm"), border = TRUE,
                 column_dend_reorder = FALSE,
                 row_names_gp = gpar( fontfamily="sans",#
                                      fontsize = 7,    #
                                      col =names(labelcolors.row),
                                      fontface=names(ffaces.row)
                 ),
                 
                 column_names_gp = gpar(#
                   fontsize = 5.5,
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
                 
                 heatmap_height = unit(22, "cm") ,
                 
                 heatmap_legend_param = list(
                   
                   legend_direction = "vertical",
                   
                   legend_width = unit(6, "cm"))
                 
  )

######################################################
# end for special management of species overlap set


out.list[[indiIDstring]][["ovl"]]=list()
out.list[[indiIDstring]][["ovl"]]<-hm.Ovl
fileName=paste('LASAGNAPLOT_OVL_', indiIDstring,'.pdf',sep="")

pdf(fileName,width = 20, height=26)
#return(list( hm.Ovl, )
  plot(hm.Ovl)
dev.off()

hm.Ovl2rda<- grid.grabExpr(draw(hm.Ovl,
                               heatmap_legend_side="bottom",
                               annotation_legend_side="bottom",
                               legend_grouping = "original")
                          )
fnOvl=paste('hm.Ovl2rda_', indiIDstring,'.rda',sep="")
save(hm.Ovl2rda,file=fnOvl)

return(out.list)
}
else if(length(NULL)==0){return(out.list)
} #length(NULL) is 0

}


