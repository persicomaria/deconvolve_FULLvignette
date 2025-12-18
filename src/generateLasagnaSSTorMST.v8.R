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

                                    ExperimentWithExtra,

                                    WSmat1,# it is generated inside main script with cbind(SmatTarget,SmatSource)
                                    WSmat2,
                                    setA,# disjoint set for bacteria belonging to REF COMMUNITY only
                                    setB,# disjoint set for bacteria belonging to SOURCE COMMUNITY only
                                    setC, # NULL or overlap set of bacteria that have been detected both in REF COMMUNITY and SOURCE COMMUNITY
                                    wHat,
                                    wRef,
                                    dref,
                                    dhat,
                                    cmpdsSet,
                                    nClBact,
                                    nClCPDS )
{

out.list=list()
out.list[[indiIDstring]]=list()
  
library("ComplexHeatmap")
"%w/o%" <- function(x, y) x[!x %in% y] #--  x without y
source("./src/heatmapDisjointBacteriaSet.R") 
source("./src/heatmapOvlBacteriaSet.R")

load("~/deconvolve_github_persicomaria/deconvolve_FULLvignette/Data/NAMSandNAMSinv.updated.rda")

stopifnot(length(cmpdsSet)>=4)

#define color functions
define_colFun<-function(x)
{
  refN<-ceiling(max(abs(range(x))))
  breakN=seq.int(-refN, refN, length.out=11)
  col_fun = colorRamp2(breakN,colorRampPalette( c("navy","blue","aquamarine","lightblue","#F8F8F8","white","lightyellow","yellow","orange","violetred1","magenta"))(11))
  return(col_fun)
}

######################## LASAGNA PLOT AIMED AT EXPLORING THE GOODNESS OF ALGORITHMIC SOLUTION FOR DISJOINT SETS OF BACTERIA, ONE SET BEING SUBSET OF REFERENCE COMMUNITY, THE OTHER BEING THE ALGORITHMIC SOLUTION OF DECONVOLVE PROCEDURE; THE CODE IN THIS R SCRIPT GENERATE A COMPLEX HEATMAP WITH CENTRAL HEATMAP, LATERAL BARPLOTS AND BOTTOM BARPLOTS; AT THE BOTTOM OF THE HEATMAP THERE ARE TWO BARPLOTS SHOWING ESTIMATED METABOLOME DERIVED FROM ALGORITHMIC SELECTION OF DIGITAL BACTERIA IN PROVIDED DICTIONARY BACTERIA SELECTION CAN BE INSPECT TOGETHER WITH BACTERIA BELONGING TO SET OF REFERENCE MICROBIAL COMMUNITY SO THAT THE USER CAN COMPARE HOW CLOSE OR FAR IS THE OUTPUTTED COMMUNITY RESPECT THE REFERENCE; IN THIS VISUALIZATION OUTPUTTE BACTERIA SET IS A disjoint BACTERIA SET RESPECT MICROBIAL SET CONSTITUTING THE REFERENCE COMMUNITY; THE VALUES OF THE HEATMAP ARE DERIVED FROM PRMT METABOLITE SCORES  MULTIPLIED BY PROCEDURE OUTPUTTED weights; PRMT SCORES ARE AN ENCODING USED TO DERIVE DIGITAL MICROBES AS DICTIONARY OF SINGLE MICROBE METABOLIC POTENTIAL COLLECTION

#if(Dsj_OR_Ovl_OR_Both=='Dsj' || Dsj_OR_Ovl_OR_Both=='Both'){
#ExperimentWithExtra=colnames(Smat23)  #@

#uni2=unique(c(setA,setB,ExperimentWithExtra))

#WSmat=inputdata #@
WSmatDisj=WSmat1 #WSmat[,uni2]#,c(setA,setB)
#dim(WSmatDisj)
#length(uni2)
inputData.1<-t(as.matrix(WSmatDisj)) ##### Dsj contains setA from ref (diseaseIndi), setB from hea plus extras  ### after transposing
                                     ############################ compounds are in col names ,
                                     ############################ species as rownames


############## CLUSTERING ############
bacteria.clust=hclust(dist(inputData.1))

dend = as.dendrogram(bacteria.clust)
dend = color_branches(dend, k = nClBact)


#cmpdsSet=allcmpdfFromPCsLdgs[[heaString]] #@
cmpds.clust=hclust(dist(inputdata[cmpdsSet,]))

dendcpd = as.dendrogram(cmpds.clust)
dendcpd = color_branches(dendcpd, k = nClCPDS)


datareduced2plot=inputData.1[,cmpdsSet]
rownames(datareduced2plot)<-newNAMS[rownames(inputData.1)]

##################### associating Dref values to colors #################################
# check if compounds names are associated to PRMT scores
myDref<-dref[cmpdsSet]
myDhat<-dhat[cmpdsSet]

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
############################## ROW LABELS COLOR AND FONT#####################################################
ffaces.row=rownames(inputData.1)#
names(ffaces.row)[which(rownames(inputData.1) %in% setA)]<-"bold.italic" #
names(ffaces.row)[which(rownames(inputData.1) %in% setB)]<-"plain" #
names(ffaces.row)[which(rownames(inputData.1) %in% ExperimentWithExtra)]<-"bold" #

labelcolors.row=rownames(inputData.1)
names(labelcolors.row)[which(rownames(inputData.1) %in% setA)]<-"darkgreen" # the color for reference
names(labelcolors.row)[which(rownames(inputData.1) %in% setB)]<-"brown4"

if(!is.null(ExperimentWithExtra)){
names(labelcolors.row)[which(rownames(inputData.1) %in% ExperimentWithExtra)]<-"orange"


}


################## generate row ANNOTATION (bacteria )
all.uni=unique(colnames(WSmat1)) #@
tmpVec2wHatBARPLOT=rep(0,len=length(all.uni)) #dim(datareduced2plot)[1])
names(tmpVec2wHatBARPLOT)<-rownames(inputData.1)#@rownames(inputData.1)
#wHat=deconvolveResultScenario1_Reverse[[heaString]][["wHat_ReverseORReverseInt"]] #@

##names.wHatWithoutCommon=names(wHat) %w/o% setC #--  x without y
#@
#toBeInBarPlot=which(names(what) %in% setB)
##wHatWithoutCommon=wHat[names.wHatWithoutCommon]
#length(wHatWithoutCommon)

idxSourceSpec <- which(names(tmpVec2wHatBARPLOT) %in% unique(c(setB,ExperimentWithExtra)) ) #@ExperimentWithExtra
#idxSourceSpec
tmpVec2wHatBARPLOT[idxSourceSpec] <- wHat[which(names(wHat) %in% unique(c(setB,ExperimentWithExtra)))] #as.vector(wHatWithoutCommon)

tmpVec2wRefBarplot=rep(0,len=length(all.uni)) # remeber that in this code the ref is the PATIENT
names(tmpVec2wRefBarplot)<-rownames(inputData.1)
#wRef = deconvolveResultScenario1_Reverse[[heaString]][["wref"]] #@

#names.wRefWithoutCommon=names(wRef) %w/o% setC #--  x without y
#wRefWithoutCommon=wRef[names.wRefWithoutCommon]

idxRefSpec<-which(names(tmpVec2wRefBarplot) %in% setA ) #names(wRefWithoutCommon))
tmpVec2wRefBarplot[idxRefSpec] <- wRef[names(wRef) %in% setA] #wRefWithoutCommon

row_ha = rowAnnotation(foo = anno_empty(border = TRUE),
                       "wRefPat" = anno_barplot(tmpVec2wRefBarplot,
                                                which = "row",
                                                height = 10,                                                   gp=gpar(fill=rep("green",len=length(tmpVec2wRefBarplot)))
                       ),
                       "wHatHeaPert" = anno_barplot(tmpVec2wHatBARPLOT, which = "row",
                                              height = 10,                                                   gp=gpar(fill=rep("brown",len=length(tmpVec2wHatBARPLOT)))
                       )
)


hm.disj<-heatmapDisjointBacteriaSet(
  indiIDstring,
  datareduced2plot,
  col_fun,
  dend,
  dendcpd,
  labelcolors.row,
  ffaces.row,
  row_ha,
  column_ha_bottom,
  #column_ha_bottom.2,
  nClBact,
  nClCPDS)

hm.dsj2rda<- grid.grabExpr(draw(hm.disj,
                               heatmap_legend_side="bottom",
                               annotation_legend_side="bottom",
                               legend_grouping = "original")
                          )
fnDsj=paste('hm.dsj2rda_', indiIDstring,'.rda',sep="")
save(hm.dsj2rda,file=fnDsj)

out.list[[indiIDstring]][["disj"]]=list()
out.list[[indiIDstring]][["disj"]]<-hm.disj

fileName=paste('LASAGNAPLOT.DISJ_', indiIDstring,'.pdf',sep="")
pdf(fileName, height=18)
#return(list( hm.disj, )
  plot(hm.disj)
dev.off()

#}else if(Dsj_OR_Ovl_OR_Both=='Ovl' || Dsj_OR_Ovl_OR_Both =='Both'){

############################### if there is an overlap set when comparing target community bacteria's set with source community set
if(length(setC)>0){
# rearrangement of the information inside WS to have pair fromTarget-fromSource close together in the dataframe
#finalDF=data.frame()
#  for(ele1 in 1:length(setC)){

#    ele2=paste0('ref_',ele1,sep="")
#    tmp.df=rbind(inputData.1[ele1,],inputData.1[ele2,])
#    finalDF=rbind(finalDF,tmp.df)
#  }

  #WSmatOvl=WSmat[,setC]#,c(setA,setB)
  #idxOvlSet=grep('ref_', colnames(WSmat))
  #setCref=colnames(WSmat)[idxOvlSet]
WSmatOvlTargetSource= WSmat2#WSmat[,c(paste0('ref_',setC),colnames(setC))]
inputData.2<-t(as.matrix(WSmatOvlTargetSource)) ######## after transposing
  ############################ compounds are in col names ,
  ############################ species as rownames


############## CLUSTERING ############
bacteria.clust=hclust(dist(inputData.2))

cmpds.clust=hclust(dist(inputdata[cmpdsSet,]))
dend = as.dendrogram(bacteria.clust)
dend = color_branches(dend, k = nClBact)

dendcpd = as.dendrogram(cmpds.clust)
dendcpd = color_branches(dendcpd, k = nClCPDS)

datareduced2plotForOvl=inputData.2[,cmpdsSet]

##################### associating Dref values to colors #################################
  # check if compounds names are associated to PRMT scores
myDref<-dref[cmpdsSet]
myDhat<-dhat[cmpdsSet]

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

############################## ROW LABELS COLOR AND FONT#####################################################
  setCref=paste0('ref_',setC)
  ffaces.row=rownames(inputData.2)#
  names(ffaces.row)[which(rownames(inputData.2) %in% setC)]<-"plain" #
  names(ffaces.row)[which(rownames(inputData.2) %in% setCref)]<-"bold.italic" #

  labelcolors.row=rownames(inputData.2)
  names(labelcolors.row)[which(rownames(inputData.2) %in% setC)]<-"darkgreen" # the color for reference
  names(labelcolors.row)[which(rownames(inputData.2) %in% setCref)]<-"lightgreen"



  ################## generate row ANNOTATION (bacteria )
  tmpVec2wHatBARPLOT=rep(0,len=dim(datareduced2plotForOvl)[1])
  names(tmpVec2wHatBARPLOT)<-rownames(inputData.2)
  idxSourceSpec<-which(names(tmpVec2wHatBARPLOT) %in% names(wHat)[setC])
  tmpVec2wHatBARPLOT[idxSourceSpec] <- wHat

  tmpVec2wRefBarplot=rep(0,len=dim(datareduced2plotForOvl)[1])
  names(tmpVec2wRefBarplot)<-rownames(inputData.2)

  idxRefSpec<-which(names(tmpVec2wRefBarplot) %in% names(wRef)[setC])
  tmpVec2wRefBarplot[idxRefSpec] <- as.vector(wRef)

  row_ha = rowAnnotation(foo = anno_empty(border = TRUE),
                         "wRef" = anno_barplot(tmpVec2wRefBarplot,
                                                  which = "row",
                                                  height = 10,                                                   gp=gpar(fill=rep("green",len=length(tmpVec2wRefBarplot)))
                         ),
                         "wHat" = anno_barplot(tmpVec2wHatBARPLOT, which = "row",
                                                height = 10,                                                   gp=gpar(fill=rep("brown",len=length(tmpVec2wHatBARPLOT)))
                         )
  )

hm.Ovl<-heatmapOvlBacteriaSet(
  indiIDstring,
  datareduced2plotForOvl,
  col_fun,
  dend,
  dendcpd,
  labelcolors.row,
  ffaces.row,
  row_ha,
  column_ha_bottom,
                                #column_ha_bottom.2,
  nClBact,
  nClCPDS)

######################################################
# end for special management of species overlap set


out.list[[indiIDstring]][["ovl"]]=list()
out.list[[indiIDstring]][["ovl"]]<-hm.Ovl
fileName=paste('LASAGNAPLOT.OVL_', indiIDstring,'.pdf',sep="")

pdf(fileName, height=18)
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


