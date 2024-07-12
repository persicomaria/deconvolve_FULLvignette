generateLasagnaFromWSmat = function(

# visualization of the results for cvx based algoritmic procedure
# the user can visualize the results by inspecting lateral and bottom barplots accompanying the core central heatmap where WS values are color coded
# this enables to evaluate how good are the weights provided by cvx based algoritmic procedure in approaching the d reference vector (bar at bottom)
# with a zooming on the values for PRMT metabolite scores at the level of single selected specis
# (lateral bar plot and color coded values inside the cell of the heatmap)
                                    sSTnoOvl_nSTwithOvl,# STS single target source pair or dataset; MTS we want to generate plots representative of a cohort where #there #chances are to have individuals have bacteria set in common

                                    indiIDstring,#

                                    ExperimentWithExtra=extrasORnull,

                                    WSmat,# it is generated inside main script with cbind(SmatTarget,SmatSource)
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


stopifnot(length(cmpdsSet)>=4)

#define color functions
define_colFun<-function(x)
{
  refN<-ceiling(max(abs(range(x))))
  breakN=seq.int(-refN, refN, length.out=11)
  col_fun = colorRamp2(breakN,colorRampPalette( c("navy","blue","aquamarine","lightblue","#F8F8F8","white","lightyellow","yellow","orange","violetred1","magenta"))(11))
  return(col_fun)
}

WSmatDisj=WSmat[,c(setA,setB)]


inputData.1<-t(as.matrix(WSmatDisj)) ######## after transposing
                                 ############################ compounds are in col names ,
                                 ############################ species as rownames


############## CLUSTERING ############
bacteria.clust=hclust(dist(inputData.1))


cmpds.clust=hclust(dist(inputdata[cmpdsSet,]))

datareduced2plot=inputData.1[,cmpdsSet]

##################### associating Dref values to colors #################################
# check if compounds names are associated to PRMT scores
myDref<-dref[cmpdsSet]
myDhat<-dhat[cmpdsSet]

col_fun <-define_colFun(x=as.vector(datareduced2plot))
col_fun_Dboth<-define_colFun(x=c(as.vector(myDref),as.vector(myDhat)))

dend = as.dendrogram(bacteria.clust)
dend = color_branches(dend, k = nClBact)

dendcpd = as.dendrogram(cmpds.clust)
dendcpd = color_branches(dendcpd, k = nClCPDS)
############################## ROW LABELS COLOR AND FONT#####################################################
ffaces.row=rownames(inputData.1)#
names(ffaces.row)[which(rownames(inputData.1) %in% setA)]<-"bold.italic" #
names(ffaces.row)[which(rownames(inputData.1) %in% setB)]<-"plain" #

labelcolors.row=rownames(inputData.1)
names(labelcolors.row)[which(rownames(inputData.1) %in% setA)]<-"darkgreen" # the color for reference
names(labelcolors.row)[which(rownames(inputData.1) %in% setB)]<-"brown4"

if(ExperimentWithExtra != NULL){

extrasIDs=names(labelcolors.row) %in% extrasORnull

names(labelcolors.row)[extrasIDs]<-"orange"

}


################## generate row ANNOTATION (bacteria )
tmpVec2wHatBARPLOT=rep(0,len=dim(datareduced2plot)[1])
names(tmpVec2wHatBARPLOT)<-rownames(inputData.1)
idxSourceSpec<-which(names(tmpVec2wHatBARPLOT) %in% names(wHat))
tmpVec2wHatBARPLOT[idxSourceSpec] <- wHat

tmpVec2wRefBarplot=rep(0,len=dim(datareduced2plot)[1])
names(tmpVec2wRefBarplot)<-rownames(inputData.1)

idxRefSpec<-which(names(tmpVec2wRefBarplot) %in% names(wRef))
tmpVec2wRefBarplot[idxRefSpec] <- as.vector(wRef)

row_ha = rowAnnotation(foo = anno_empty(border = TRUE),
                       "wRefSim" = anno_barplot(tmpVec2wRefBarplot,
                                                which = "row",
                                                height = 10,                                                   gp=gpar(fill=rep("green",len=length(tmpVec2wRefBarplot)))
                       ),
                       "wHat1" = anno_barplot(tmpVec2wHatBARPLOT, which = "row",
                                              height = 10,                                                   gp=gpar(fill=rep("brown",len=length(tmpVec2wHatBARPLOT)))
                       )
)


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

if(sSTnoOvl_nSTwithOvl=='sSTnoOvl'){

hm.disj<-heatmapDisjointBacteriaSet(datareduced2plot,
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

 }else if(sSTnoOvl_nSTwithOvl=='nSTwithOvl'){

stopifnot(length(setC)>0)


finalDF=data.frame()
for(ele1 in 1:length(setC)){

ele2=paste0('ref_',ele1,sep="")
tmp.df=rbind(inputData.1[ele1],inputData.1[ele2])
finalDF=rbind(finalDF,tmp.df)


}

idxOvlSet=grep('ref_', colnames(WSmat))
setCref=colnames(WSmat)[idxOvlSet]
WSmatOvl=WSmat[,colnames(WSmat)[idxOvlSet],colnames(setC)]
inputData.2<-t(as.matrix(WSmatOvl)) ######## after transposing
                                 ############################ compounds are in col names ,
                                 ############################ species as rownames


############## CLUSTERING ############
bacteria.clust=hclust(dist(inputData.2))


cmpds.clust=hclust(dist(inputdata[cmpdsSet,]))

datareduced2plotForOvl=inputData.2[,cmpdsSet]

##################### associating Dref values to colors #################################
# check if compounds names are associated to PRMT scores
myDref<-dref[cmpdsSet]
myDhat<-dhat[cmpdsSet]

col_fun <-define_colFun(x=as.vector(datareduced2plotForOvl))
col_fun_Dboth<-define_colFun(x=c(as.vector(myDref),as.vector(myDhat)))

dend = as.dendrogram(bacteria.clust)
dend = color_branches(dend, k = nClBact)

dendcpd = as.dendrogram(cmpds.clust)
dendcpd = color_branches(dendcpd, k = nClCPDS)
############################## ROW LABELS COLOR AND FONT#####################################################
ffaces.row=rownames(inputData.2)#
names(ffaces.row)[which(rownames(inputData.2) %in% setC)]<-"plain" #
names(ffaces.row)[which(rownames(inputData.2) %in% setCref)]<-"bold.italic" #

labelcolors.row=rownames(inputData.2)
names(labelcolors.row)[which(rownames(inputData.2) %in% setC)]<-"darkgreen" # the color for reference
names(labelcolors.row)[which(rownames(inputData.2) %in% setCref)]<-"lightgreen"

#if(ExperimentWithExtra != NULL){

#extrasIDs=names(labelcolors.row) %in% extrasORnull

#names(labelcolors.row)[extrasIDs]<-"orange"

#}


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
                       "wRefSim" = anno_barplot(tmpVec2wRefBarplot,
                                                which = "row",
                                                height = 10,                                                   gp=gpar(fill=rep("green",len=length(tmpVec2wRefBarplot)))
                       ),
                       "wHat1" = anno_barplot(tmpVec2wHatBARPLOT, which = "row",
                                              height = 10,                                                   gp=gpar(fill=rep("brown",len=length(tmpVec2wHatBARPLOT)))
                       )
)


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


hm.Ovl<-heatmapOvlBacteriaSet(datareduced2plotForOvl,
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



 }# end for special management of species overlap set

return(list=c(hm.disj,hm.Ovl))
                                              }
