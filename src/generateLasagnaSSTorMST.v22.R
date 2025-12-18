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
                                    wref,
                                    
                                    dstart,
                                    dHat,
                                    dref,
                                    cmpdsSetLdgs01,#Disj,
                                    #cmpdsSetOvl,
                                    
                                    nClBact,
                                    nClCPDS ,
                                    selectedSpeciesByRelAbuChangeStartHat
                                    )
{
  #@indiIDstring="hea2"
out.list=list()
out.list[[indiIDstring]]=list()
  
#  library("ComplexHeatmap")
#library(dendextend)
  "%w/o%" <- function(x, y) x[!x %in% y] #--  x without y
  source("./src/heatmapDisjointBacteriaSet.R") 
  #source("./src/heatmapOvlBacteriaSet.R") # this did not work so I have embedded in this function !!!
  
  load("./Data/NAMSandNAMSinv.updated.rda")
  
  stopifnot(length(cmpdsSetLdgs01)>=4)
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
  #@WSmat1<-tolasagnaplot
  inputData.1<-t(as.matrix(WSmat1)) ##### Dsj contains setA from ref (diseaseIndi), setB from hea plus extras  ### after transposing
  ############################ compounds are in col names ,
  ############################ species as rownames
  #idx.parvula=grep("29466",rownames(inputData.1))
  #rownames(inputData.1)[idx.parvula]
  
  #@nClBact=4
  ############## CLUSTERING ############
  bacteria.clust=hclust(dist(inputData.1))
  cat("clustering from full swmat\n")
  dend = as.dendrogram(bacteria.clust)
  dend = color_branches(dend, k = nClBact)  
  
  #@cmpdsSetLdgs01=PCAbacteria_allcmpdFromPCsLdgs[['hea2']]
  datareduced2plot=inputData.1[,cmpdsSetLdgs01]
  #rownames(datareduced2plot)
  #[225] "310298_ref"        "411463_ref"        "1122975_ref"       "665950_ref"        "1302863_ref" 
  
  #cmpdsSet=allcmpdfFromPCsLdgs[[heaString]] #@
  cmpds.clust=hclust(dist(t(datareduced2plot)))
  #@nClCPDS=4
  dendcpd = as.dendrogram(cmpds.clust)
  dendcpd = color_branches(dendcpd, k = nClCPDS)
  ######################################################## barplots alias rows annotations ##################################
  
  # values of the start community to be visualized in the rows-barplot
  tmpVec2wStartBARPLOT.full=rep(0,len=dim(datareduced2plot)[1]) #length(all.uni)) #
  names(tmpVec2wStartBARPLOT.full)<-rownames(datareduced2plot)
  
  tmpVec2wStartBARPLOT.partial<-wstart
  names(tmpVec2wStartBARPLOT.partial)<-paste(names(wstart),'_start',sep="")
  
  idx.start =  which(names(tmpVec2wStartBARPLOT.full) %in% names(tmpVec2wStartBARPLOT.partial))
  
  tmpVec2wStartBARPLOT.full[idx.start] <- as.vector(tmpVec2wStartBARPLOT.partial) #as.vector(wHatWithoutCommon)
  cat(length(tmpVec2wStartBARPLOT.full),"\n")
  
  # estimated values to be visualized in the rows-barplot
  tmpVec2wHatBARPLOT.full = rep(0,len=dim(datareduced2plot)[1]) #length(all.uni)) #
  names(tmpVec2wHatBARPLOT.full)<-rownames(datareduced2plot)
  
  tmpVec2wHatBARPLOT.partial<-wHat
  names(tmpVec2wHatBARPLOT.partial)<-paste(names(wHat),'_hat',sep="")
  
  idx.hat =  which(names(tmpVec2wHatBARPLOT.full) %in% names(tmpVec2wHatBARPLOT.partial))
  
  tmpVec2wHatBARPLOT.full[idx.hat] <- tmpVec2wHatBARPLOT.partial[,1] #as.vector(wHatWithoutCommon)
  cat(length(tmpVec2wHatBARPLOT.full),"\n")
  
  # values of ref community to be visualized in the rows-barplot
  tmpVec2wRefBarplot.full = rep(0,len=dim(datareduced2plot)[1]) # remeber that in this code the ref is the PATIENT
  names(tmpVec2wRefBarplot.full)<-rownames(datareduced2plot)
  
  tmpVec2wRefBarplot.partial<-wref
  names(tmpVec2wRefBarplot.partial)<-paste(names(wref),'_ref',sep="")
  
  idx.ref =  which(names(tmpVec2wRefBarplot.full) %in% names(tmpVec2wRefBarplot.partial))
  
  tmpVec2wRefBarplot.full[idx.ref] <-  as.vector(tmpVec2wRefBarplot.partial)
  
  
  tmpVec2wRefBarplot.full.rrdr<-tmpVec2wRefBarplot.full[as.hclust(dend.ssY)[3]$order]
  tmpVec2wHatBarplot.full.rrdr<-tmpVec2wHatBARPLOT.full[as.hclust(dend.ssY)[3]$order]
  tmpVec2wStartBarplot.full.rrdr<-tmpVec2wStartBARPLOT.full[as.hclust(dend.ssY)[3]$order]
  
  
  
  row_ha = rowAnnotation(foo = anno_empty(border = TRUE),
                         "wR" = anno_barplot(tmpVec2wRefBarplot.full.rrdr,
                                                  which = "row",
                                                  height = 10, 
                                                  gp=gpar(fill=rep("grey80",len=length(tmpVec2wRefBarplot.full.rrdr)))
                         ),
                         "wH" = anno_barplot( tmpVec2wHatBarplot.full.rrdr, which = "row",
                                                       height = 10,
                                                       gp=gpar(fill=rep("grey40",len=length(tmpVec2wHatBarplot.full.rrdr)))
                         ),"wS" = anno_barplot( tmpVec2wStartBarplot.full.rrdr, which = "row",
                                                       height = 10,
                                                       gp=gpar(fill=rep("grey30",len=length(tmpVec2wStartBarplot.full.rrdr)))
                         )
  )
  ##################### associating Dref values to colors ###################################################################
  # check if compounds names are associated to PRMT scores
  
  myDstart<-dstart[cmpdsSetLdgs01]
  myDhat<-dHat[cmpdsSetLdgs01]
  myDref<-dref[cmpdsSetLdgs01]
  
  col_fun <-define_colFun(x=as.vector(datareduced2plot))
  col_fun_Dboth<-define_colFun(x=c(as.vector(myDstart),as.vector(myDhat),as.vector(myDref)))
  
  
  ############################## generate COL ANNOTATION (METABOLITES OF THE METABOLIC POTENTIAL OF TWO MICROBIAL CONSORTIA, THE SOLUTION CONSORTIUM AND THE REFERENCE CONSORTIUM )
  column_ha_bottom=columnAnnotation("Dstart"=myDstart,
                                    "Dhat"=myDhat,
                                    "Dref"=myDref,
                                    col = list("Dstart"= col_fun_Dboth,
                                               "Dhat" = col_fun_Dboth,
                                               "Dref" = col_fun_Dboth,
                                               simple_anno_size = unit(0.5, "cm"),
                                               annotation_legend_param = list(legend_direction = "vertical",
                                                                              legend_width = unit(2,   "cm") )
                                    )
  )
  #@ExtraSpeciesSet=NULL
  if (is.null(ExtraSpeciesSet)) {
    
    labelcolors.row=rownames(datareduced2plot)
    #@hat_shrd=colnames(inputdata2VisualFxPCAtraj[[heaString]][["hat.hea.shrd"]])
    names(labelcolors.row)[which(rownames(datareduced2plot) %in% hat_shrd)]<- "darkolivegreen3"
    #hat_intxtrs = 'gold3',
    #@hat_spcfc=colnames(inputdata2VisualFxPCAtraj[[heaString]][["hat.hea.spcfc"]])
    names(labelcolors.row)[which(rownames(datareduced2plot) %in% hat_spcfc)] <- 'blue'
    
    #names(labelcolors.row)[which(rownames(datareduced2plot) %in% hat_xtrs)] <- 'orange'
    #@start_shrd=colnames(inputdata2VisualFxPCAtraj[[heaString]][["start.hea.shrd"]])
    names(labelcolors.row)[which(rownames(datareduced2plot) %in% start_shrd)] <- 'darkgreen'
    #start_intxtrs='salmon',
    
    #@start_spcfc=colnames(inputdata2VisualFxPCAtraj[[heaString]][["start.hea.spcfc"]]) 
    names(labelcolors.row)[which(rownames(datareduced2plot) %in% start_spcfc)] <- 'navy'
    
    #names(labelcolors.row)[which(rownames(datareduced2plot) %in% start_xtrs)] <- 'gray40' #they were set to zeros when the procedure starts
    
    #@ref_shrd=colnames(inputdata2VisualFxPCAtraj[[heaString]][["ref.shrd"]])
    names(labelcolors.row)[which(rownames(datareduced2plot) %in% ref_shrd)] <- 'lightgreen'
    #ref_intxtrs='gold',
    
    #@ref_spcfc=colnames(inputdata2VisualFxPCAtraj[[heaString]][["ref.spcfc"]])
    names(labelcolors.row)[which(rownames(datareduced2plot) %in% ref_spcfc)] <- 'violet'
    #
    labelcolors.row.nullExtraSpeciesSet<-labelcolors.row
  } else if(!is.null(ExtraSpeciesSet)){
    
    
    labelcolors.row=rownames(datareduced2plot)
   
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
    #labelcolors.row.nullExtraSpeciesSet<-labelcolors.row
    labelcolors.row.ExtraSpeciesSetYes<-labelcolors.row
}
######################## LASAGNA PLOT AIMED AT EXPLORING THE GOODNESS OF ALGORITHMIC SOLUTION FOR DISJOINT SETS OF BACTERIA, ONE SET BEING SUBSET OF REFERENCE COMMUNITY, THE OTHER BEING THE ALGORITHMIC SOLUTION OF DECONVOLVE PROCEDURE; THE CODE IN THIS R SCRIPT GENERATE A COMPLEX HEATMAP WITH CENTRAL HEATMAP, LATERAL BARPLOTS AND BOTTOM BARPLOTS; AT THE BOTTOM OF THE HEATMAP THERE ARE TWO BARPLOTS SHOWING ESTIMATED METABOLOME DERIVED FROM ALGORITHMIC SELECTION OF DIGITAL BACTERIA IN PROVIDED DICTIONARY BACTERIA SELECTION CAN BE INSPECT TOGETHER WITH BACTERIA BELONGING TO SET OF REFERENCE MICROBIAL COMMUNITY SO THAT THE USER CAN COMPARE HOW CLOSE OR FAR IS THE OUTPUTTED COMMUNITY RESPECT THE REFERENCE; IN THIS VISUALIZATION OUTPUTTE BACTERIA SET IS A disjoint BACTERIA SET RESPECT MICROBIAL SET CONSTITUTING THE REFERENCE COMMUNITY; THE VALUES OF THE HEATMAP ARE DERIVED FROM PRMT METABOLITE SCORES  MULTIPLIED BY PROCEDURE OUTPUTTED weights; PRMT SCORES ARE AN ENCODING USED TO DERIVE DIGITAL MICROBES AS DICTIONARY OF SINGLE MICROBE METABOLIC POTENTIAL COLLECTION

############################## ROW LABELS COLOR AND FONT#####################################################

################## generate row ANNOTATION (bacteria )
 #@selectedSpeciesByRelAbuChangeStartHat=diff.vec[[heaString]][[as.character(0.09)]]
  
  
 
if(!is.null(selectedSpeciesByRelAbuChangeStartHat)){
  #load("")
  myRefs.idx=grep('_ref',rownames(datareduced2plot))
  
  sel=c(paste(selectedSpeciesByRelAbuChangeStartHat,'_start',sep=""),
        paste(selectedSpeciesByRelAbuChangeStartHat,'_hat',sep=""))
  
  finalSelection=c(rownames(datareduced2plot)[myRefs.idx],sel)
  datareduced3plot<-datareduced2plot[finalSelection,]
  #head(datareduced3plot)
  #head(datareduced2plot)
  bacteria.clust.ssYes=hclust(dist(datareduced3plot))
  cat("clustering bacteria in the reduced matrix dist\n")
  dend.ssY = as.dendrogram(bacteria.clust.ssYes)
  dend.ssY = color_branches(dend, k = nClBact)  
  
  #stopifnot(identical(as.hclust(dend.ssY)[1:4], bacteria.clust.ssYes[1:4]))
  
  
  #@cmpdsSetLdgs01=PCAbacteria_allcmpdFromPCsLdgs[['hea2']]
  #datareduced2plot=inputData.1[,cmpdsSetLdgs01]
  #rownames(datareduced2plot)
  
  #cmpdsSet=allcmpdfFromPCsLdgs[[heaString]] #@
  
  cat("clustering cmpds in the reduced matrix dist\n")
  cmpds.clust=hclust(dist(t(datareduced3plot)))
  #@nClCPDS=4
  dendcpd = as.dendrogram(cmpds.clust)
  dendcpd = color_branches(dendcpd, k = nClCPDS)
  #labelcolors.row.nullExtraSpeciesSet
  
  myIDX=which(rownames(datareduced2plot) %in% rownames(datareduced3plot))
  #myIDX
  reducedLabelColors.row=labelcolors.row.nullExtraSpeciesSet[myIDX]
  
  #tmpVec2wRefBarplot.full.rrdr<-tmpVec2wRefBARPLOT.full[as.hclust(dend.ssY)[3]$order]
  #tmpVec2wHatBarplot.full.rrdr<-tmpVec2wHatBARPLOT.full[as.hclust(dend.ssY)[3]$order]
  #tmpVec2wStartBarplot.full.rrdr<-tmpVec2wStartBARPLOT.full[as.hclust(dend.ssY)[3]$order]
  
  row_ha_reducedByThresFilter = rowAnnotation(foo = anno_empty(border = TRUE),
                                              "wR" = anno_barplot(tmpVec2wRefBarplot.full.rrdr[finalSelection],
                                                                       which = "row",
                                                                       height = 10, 
                                                                       gp=gpar(fill=rep("grey80",len=length(tmpVec2wRefBarplot.full.rrdr[finalSelection])))
                                              ),
                                              "wH" = anno_barplot( tmpVec2wHatBarplot.full.rrdr[finalSelection], which = "row",
                                                                            height = 10,
                                                                            gp=gpar(fill=rep("grey40",len=length(tmpVec2wHatBarplot.full.rrdr[finalSelection])))
                                              ),
                                               "wS" = anno_barplot( tmpVec2wStartBarplot.full.rrdr[finalSelection], which = "row",
                                                                            height = 10,
                                                                            gp=gpar(fill=rep("grey30",len=length(tmpVec2wStartBarplot.full.rrdr[finalSelection])))
                                              )
  )
  
  
  col_fun <-define_colFun(x=as.vector(datareduced3plot))
  col_fun_Dboth<-define_colFun(x=c(as.vector(myDstart),as.vector(myDhat),as.vector(myDref)))
  column_ha_bottom=columnAnnotation("Dstart"=myDstart,
                                    "Dhat"=myDhat,
                                    "Dref"=myDref,
                                    col = list("Dstart"= col_fun_Dboth,
                                               "Dhat" = col_fun_Dboth,
                                               "Dref" = col_fun_Dboth,
                                               simple_anno_size = unit(0.5, "cm"),
                                               annotation_legend_param = list(legend_direction = "vertical",
                                                                              legend_width = unit(2,   "cm") )
                                    )
  )
  
  source("./src/heatmapDisjointBacteriaSet.R")
  
  rownames(datareduced3plot)<- as.vector(newNAMS[stringr::str_split_fixed(rownames(datareduced3plot), "_", 2)[,1]])
  cat("calling hm function for species set filtered by threshold rel abu change\n")
  cat(dim(datareduced3plot)[1],"\n")
  
  hm.filtered<-heatmapDisjointBacteriaSet(
    indiIDstring,
    datareduced3plot,
    col_fun=col_fun,
    dend.ssY,
   dendcpd,
    labelcolors.row=reducedLabelColors.row,
    #ffaces.row,
    row_ha=row_ha_reducedByThresFilter,
    column_ha_bottom=column_ha_bottom,
    
    nClBact=nClBact,
    nClCPDS=nClCPDS#,
    #sel=selectedSpeciesByRelAbuChangeStartHat
  ) 
 
  
  
  out.list[[indiIDstring]][["reduced"]]=list()
  out.list[[indiIDstring]][["reduced"]]<-hm.filtered
  
  fileName=paste('LASAGNAPLOT_', indiIDstring,'.pdf',sep="")
  pdf(fileName, width =20, height=28)
  #return(list( hm.filtered, )
  plot(hm.filtered)
  dev.off()
  
  return(out.list)
  
   
}else if(is.null(selectedSpeciesByRelAbuChangeStartHat)){
  #load("")
  datareduced3plot<-datareduced2plot
  
  rownames(datareduced3plot)<- as.vector(newNAMS[stringr::str_split_fixed(rownames(datareduced2plot), "_", 2)[,1]])
  cat("calling hm function for disjoint set\n")
  source("./src/heatmapDisjointBacteriaSet.R")
  
  
  hm.full<-heatmapDisjointBacteriaSet(
    indiIDstring=indiIDstring,
    datareduced3plot,
    col_fun,
    dend,
    dendcpd,
    labelcolors.row,
    #ffaces.row,
    row_ha,
    column_ha_bottom,
    
    nClBact=nClBact,
    nClCPDS=nClCPDS
    ) 
  
  
  
  out.list[[indiIDstring]][["full"]]=list()
  out.list[[indiIDstring]][["full"]]<-hm.full
  
  fileName=paste('LASAGNAPLOT_', indiIDstring,'.pdf',sep="")
  pdf(fileName, width =20, height=28)
  #return(list( hm.full, )
  plot(hm.full)
  dev.off()
  
  return(out.list)
  
}


#draw(hm.disj)
#hm.dsj2rda<- grid.grabExpr(draw(hm.disj,
 #                              heatmap_legend_side="bottom",
  #                             annotation_legend_side="bottom",
   #                            legend_grouping = "original")
    #                      )
#fnDsj=paste('hm.dsj2rda_', indiIDstring,'.rda',sep="")
#save(hm.dsj2rda,file=fnDsj)



}
#else if(length(NULL)==0){return(out.list)
#} #length(NULL) is 0

#}


