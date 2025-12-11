generateLasagnaFromWSmat = function(

# visualization of the results for cvx based algoritmic procedure
# the user can visualize the results by inspecting lateral and bottom barplots accompanying the core central heatmap where WS values are color coded
# this enables to evaluate how good are the weights provided by cvx based algoritmic procedure in approaching the d reference vector (bar at bottom)
# with a zooming on the values for PRMT metabolite scores at the level of single selected specis
# (lateral bar plot and color coded values inside the cell of the heatmap)
# STS (single pair target source datasets); in workflow MST (multiple pairs target source datasets), we want to generate plots representative of a cohort where
#chances are to have individuals have bacteria set in common;also in case of STS (single pair target source datasets)
                                    #Dsj_OR_Ovl_OR_Both,

                                    #indiIDstring,#
                                    WSmat1,#=tolasagnaplot
                                    ExtraSpeciesSet,

                                   # it is generated inside main script with cbind(SmatTarget,SmatSource)
                                    #WSmat2,
                                    hat_shrd,#=colnames(inputdata2VisualFxPCAtraj[[heaString]][["hat.hea.shrd"]])#, disjoint set for bacteria belonging to REF COMMUNITY only
                                    hat_spcfc,#=colnames(inputdata2VisualFxPCAtraj[[heaString]][["hat.hea.spcfc"]])#, disjoint set for bacteria belonging to SOURCE COMMUNITY only
                                    hat_xtrs, # NULL or overlap set of bacteria that have been detected both in REF COMMUNITY and SOURCE COMMUNITY
                                    
                                    start_shrd,#=colnames(inputdata2VisualFxPCAtraj[[heaString]][["start.hea.shrd"]])#,
                                    start_spcfc,#=colnames(inputdata2VisualFxPCAtraj[[heaString]][["start.hea.spcfc"]])#,
                                    start_xtrs,
                                    
                                    ref_shrd,#=colnames(inputdata2VisualFxPCAtraj[[heaString]][["ref.hea.shrd"]])#,
                                    ref_spcfc,#=colnames(inputdata2VisualFxPCAtraj[[heaString]][["ref.hea.spcfc"]])#,
                                    
                                    wstart,
                                    wHat,
                                    wref,
                                    
                                    dstart,
                                    dHat,
                                    dref,
                                    cmpdsSetLdgs01,#=PCAbacteria_allcmpdFromPCsLdgs[[heaString]]
                                    #cmpdsSetOvl,
                                    
                                    nClBact,#=4
                                    nClCPDS,# =4
                                    selectedSpeciesByRelAbuChangeStartHat,#=diff.vec[[heaString]][[as.character(choosenThresh)]]
                                   selectedSpeciesByColSumsThreshRef#=selbactNamsRefstring
                                    )
{
  #@indiIDstring="hea2"
out.list=list()
#out.list[[indiIDstring]]=list()
  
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
  inputData.1<-t(as.matrix(WSmat1))
  
  if(!is.null(selectedSpeciesByRelAbuChangeStartHat)){
    #@selectedSpeciesByRelAbuChangeStartHat<-diff.vec[[heaString]][[as.character(0.09)]]
    
    startWithString=paste(selectedSpeciesByRelAbuChangeStartHat,'_start',sep="")
    cat(startWithString,"\n")
    hatWithString=paste(selectedSpeciesByRelAbuChangeStartHat,'_hat',sep="")
    cat(hatWithString,"\n")
    
    if(!is.null(selectedSpeciesByColSumsThreshRef)){
      myRefs.idx=grep('_ref',rownames(inputData.1))
      
      tmpVec.ref=rownames(inputData.1)[myRefs.idx]
      iid.ref=which(tmpVec.ref%in%selectedSpeciesByColSumsThreshRef)
      refSetRestricted=rownames(inputData.1)[myRefs.idx][iid.ref]
     
      finalSelection=c(refSetRestricted,c(startWithString,hatWithString))
      inputData.1<- inputData.1[finalSelection,]
      
      #cat("here we have parameter hat_shrd\n")
      #cat(hat_shrd,"\n")
      
      #iid.hat=which(hat_shrd %in% sel.hat)
      #sel.hat= paste(selectedSpeciesByRelAbuChangeStartHat,'_hat',sep="")
      #iid.hat.shrd=which(hat_shrd %in% sel.hat)
      
      #hat_shrd =  hat_shrd[hat_shrd %in% hatWithString]
      cat(hat_shrd,"\n")
      
      updated_hat_shrd= hat_shrd[match(hat_shrd ,hatWithString)][-which(is.na(hat_shrd[match(hat_shrd ,hatWithString)]))]
      #iid.hat.spcfc=which(hat_spcfc %in% sel.hat)
      #hat_spcfc = hat_spcfc[hat_spcfc %in% hatWithString
      cat("then\n")
      cat(updated_hat_shrd,"\n")
      cat(hat_spcfc,"\n")
      updated_hat_spcfc= hat_spcfc[match(hat_spcfc ,hatWithString)][-which(is.na(hat_spcfc[match(hat_spcfc ,hatWithString)]))]
      cat("then\n")
      cat(updated_hat_spcfc,"\n")
     
       cat("the size of the subgroups in now updated\n")
      cat(length(updated_hat_shrd),"\n")
      cat(updated_hat_shrd,"\n")
      
      cat(length(updated_hat_spcfc),"\n")
      cat(updated_hat_spcfc,"\n")
      
      #sel.start= paste(selectedSpeciesByRelAbuChangeStartHat,'_start',sep="")
      
      updated_start_shrd = start_shrd[match(start_shrd ,startWithString)][-which(is.na(start_shrd[match(start_shrd ,startWithString)]))]
      updated_start_spcfc = start_spcfc[match(start_spcfc ,startWithString)][-which(is.na(start_spcfc[match(start_spcfc ,startWithString)]))]
     
    cat("the size of the subgroups in category start is updated\n")
      cat(length(updated_start_shrd),"\n")
      cat(updated_start_shrd,"\n")
      
      cat(length(updated_start_spcfc),"\n")
      cat(updated_start_spcfc,"\n")
      
      updated_start_shrd = start_shrd[start_shrd%in%startWithString]
      cat("alternative",length(updated_start_shrd),"\n")
      cat(updated_start_shrd,"\n")
      updated_start_spcfc = start_spcfc[start_spcfc%in%startWithString]
      
      cat(length(updated_start_spcfc),"\n")
      cat(updated_start_spcfc,"\n")
      
      updated_ref_shrd = ref_shrd[ref_shrd%in%selectedSpeciesByColSumsThreshRef]
      updated_ref_spcfc = ref_spcfc[ref_spcfc%in%selectedSpeciesByColSumsThreshRef]
      
    cat("size of the subgroups updated\n")
      cat(length(updated_ref_shrd),"\n")
      cat(length(updated_ref_spcfc),"\n")
      
      wstart=wstart[which(names(wstart) %in% selectedSpeciesByRelAbuChangeStartHat)]
      wHat=wHat[which(names(wHat) %in% selectedSpeciesByRelAbuChangeStartHat)]
      
      temp.ref=stringr::str_split_fixed(selectedSpeciesByColSumsThreshRef, "_", 2)[,1]
      #temp.ref
      #names(wref)
      wref=wref[which(names(wref) %in% temp.ref)]
      #wref
      #which(names(wref) %in% temp.ref)
      #dstart,
      #dHat,
      #dref,
    }else if(is.null(selectedSpeciesByColSumsThreshRef)){
      #myRefs.idx=grep('_ref',rownames(inputData.1))
      
      sel=c(paste(selectedSpeciesByRelAbuChangeStartHat,'_start',sep=""),
            paste(selectedSpeciesByRelAbuChangeStartHat,'_hat',sep=""))
      
      finalSelection=sel
      inputData.1<- inputData.1[finalSelection,]
      
      hat_shrd =  hat_shrd[hat_shrd %in% selectedSpeciesByRelAbuChangeStartHat]
      hat_spcfc = hat_spcfc[hat_spcfc %in% selectedSpeciesByRelAbuChangeStartHat]
      #hat_xtrs, # NULL or overlap set of bacteria that have been detected both in REF COMMUNITY and SOURCE COMMUNITY
      
      start_shrd =  start_shrd[start_shrd %in% selectedSpeciesByRelAbuChangeStartHat]
      start_spcfc = start_spcfc[start_spcfc %in% selectedSpeciesByRelAbuChangeStartHat]
      #start_xtrs
      
      #ref_shrd = ref_shrd[ref_shrd%in%selectedSpeciesByColSumsThreshRef]
      #ref_spcfc = ref_spcfc[ref_spcfc%in%selectedSpeciesByColSumsThreshRef]
      
      wstart=wstart[which(names(wstart) %in% selectedSpeciesByRelAbuChangeStartHat)]
      wHat=wHat[which(names(wHat) %in% selectedSpeciesByRelAbuChangeStartHat)]
      
     # wref=wref[which(names(wref) %in% selectedSpeciesByColSumsThreshRef)]
      
      
    }
    
    
  }else  if(is.null(selectedSpeciesByRelAbuChangeStartHat)){
    #@selectedSpeciesByRelAbuChangeStartHat<-diff.vec[[heaString]][[as.character(0.09)]]
    
    if(!is.null(selectedSpeciesByColSumsThreshRef)){
      myRefs.idx=grep('_ref',rownames(inputData.1))
      
      tmpVec.ref=rownames(inputData.1)[myRefs.idx]
      iid.ref=which(tmpVec.ref%in%selectedSpeciesByColSumsThreshRef)
      refSetRestricted=rownames(inputData.1)[myRefs.idx][iid.ref]
      
      #finalSelection=c(refSetRestricted,union())
      idx.inputData.withoutref=grep('_ref',rownames(inputData.1))
      inputData.1.tmp=inputData.1[-idx.inputData.withoutref,]
       
      inputData.1=rbind( inputData.1.tmp,inputData.1[refSetRestricted,])
      
    #hat_shrd =  hat_shrd[hat_shrd %in% selectedSpeciesByRelAbuChangeStartHat]
    #hat_spcfc = hat_spcfc[hat_spcfc %in% selectedSpeciesByRelAbuChangeStartHat]
      #hat_xtrs, # NULL or overlap set of bacteria that have been detected both in REF COMMUNITY and SOURCE COMMUNITY
      
    #start_shrd =  start_shrd[start_shrd %in% selectedSpeciesByRelAbuChangeStartHat]
    # start_spcfc = start_spcfc[start_spcfc %in% selectedSpeciesByRelAbuChangeStartHat]
      #start_xtrs
      
      ref_shrd = ref_shrd[ref_shrd%in%selectedSpeciesByColSumsThreshRef]
      ref_spcfc = ref_spcfc[ref_spcfc%in%selectedSpeciesByColSumsThreshRef]
      
     # wstart=wstart[which(names(wstart) %in% selectedSpeciesByRelAbuChangeStartHat)]
    #  wHat=wHat[which(names(wHat) %in% selectedSpeciesByRelAbuChangeStartHat)]
      
      temp.ref=stringr::str_split_fixed(selectedSpeciesByColSumsThreshRef, "_", 2)[,1]
      #temp.ref
      #names(wref)
      wref=wref[which(names(wref) %in% temp.ref)]
      #dstart,
      #dHat,
      #dref,
    }else if(is.null(selectedSpeciesByColSumsThreshRef)){
    
      #inputData.1=inputData.1
      updated_hat_shrd=hat_shrd#=colnames(inputdata2VisualFxPCAtraj[[heaString]][["hat.hea.shrd"]])#, disjoint set for bacteria belonging to REF COMMUNITY only
      updated_hat_spcfc=hat_spcfc#=colnames(inputdata2VisualFxPCAtraj[[heaString]][["hat.hea.spcfc"]])#, disjoint set for bacteria belonging to SOURCE COMMUNITY only
      updated_hat_xtrs=hat_xtrs # NULL or overlap set of bacteria that have been detected both in REF COMMUNITY and SOURCE COMMUNITY
      
      updated_start_shrd=start_shrd#=colnames(inputdata2VisualFxPCAtraj[[heaString]][["start.hea.shrd"]])#,
      updated_start_spcfc=start_spcfc#=colnames(inputdata2VisualFxPCAtraj[[heaString]][["start.hea.spcfc"]])#,
      updated_start_xtrs=start_xtrs
      
      updated_ref_shrd=ref_shrd#=colnames(inputdata2VisualFxPCAtraj[[heaString]][["ref.hea.shrd"]])#,
      updated_ref_spcfc=ref_spcfc#=colnames(inputdata2VisualFxPCAtraj[[heaString]][["ref.hea.spcfc"]])#,
      
      cat("no  updating the size of categories is required !\n")
    }
   
  }
  ####### end of updating the size of categories shrd and specific in both case and ref sets due to requested filtering 
  
  
   ##### Dsj contains setA from ref (diseaseIndi), setB from hea plus extras  ### after transposing
  ############################ compounds are in col names ,
  ############################ species as rownames
  #idx.parvula=grep("29466",rownames(inputData.1))
  #rownames(inputData.1)[idx.parvula]
  
  #@nClBact=4
  ############## CLUSTERING ############
  cat("now the size for swmat is:\n")
  cat(dim(inputData.1),"\n")
  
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
  #### attempt to tackle the barplot ordering error Tue 12-11-24 using match function
  # values of the start community to be visualized in the rows-barplot
  
  tmpVec2wStartBARPLOT.full=rep(0,len=dim(datareduced2plot)[1]) #length(all.uni)) #
  #length(tmpVec2wStartBARPLOT.full)
  
  names(tmpVec2wStartBARPLOT.full)<-rownames(datareduced2plot)#[as.hclust(dend)[3]$order]
  new.names.wstart<-paste(names(wstart),'_start',sep="")
  tmp.names2startBarplot=paste(names(wstart)[match(names(tmpVec2wStartBARPLOT.full),new.names.wstart)],'_start',sep="")
  tmpVec2wStartBARPLOT.full[tmp.names2startBarplot]<-as.vector(wstart[match(names(tmpVec2wStartBARPLOT.full),new.names.wstart)])
  
  tmpVec2wStartBARPLOT.full=tmpVec2wStartBARPLOT.full[-which(is.na( tmpVec2wStartBARPLOT.full))]
  #tail(tmpVec2wStartBARPLOT.full)
 
  
  # estimated values to be visualized in the rows-barplot
  tmpVec2wHatBARPLOT.full = rep(0,len=dim(datareduced2plot)[1]) #length(all.uni)) #
  names(tmpVec2wHatBARPLOT.full)<-rownames(datareduced2plot)#[as.hclust(dend)[3]$order]
  
  new.names.wHat<-paste(names(wHat),'_start',sep="")
  tmp.names2hatBarplot=paste(names(wHat)[match(names(tmpVec2wHatBARPLOT.full),new.names.wHat)],'_hat',sep="")
  tmpVec2wHatBARPLOT.full[tmp.names2hatBarplot]<-as.vector(wHat[match(names(tmpVec2wHatBARPLOT.full),new.names.wHat)])
  
  tmpVec2wHatBARPLOT.full=tmpVec2wHatBARPLOT.full[-which(is.na( tmpVec2wHatBARPLOT.full))]
  
  cat(length(tmpVec2wHatBARPLOT.full),"\n")
  
  # values of ref community to be visualized in the rows-barplot
  tmpVec2wRefBARPLOT.full = rep(0,len=dim(datareduced2plot)[1]) # remeber that in this code the ref is the PATIENT
  names(tmpVec2wRefBARPLOT.full)<-rownames(datareduced2plot)#[as.hclust(dend)[3]$order]
  
  new.names.wRef<-paste(names(wref),'_ref',sep="")
  tmp.names2refBarplot=paste(names(wref)[match(names(tmpVec2wRefBARPLOT.full),new.names.wRef)],'_ref',sep="")
  tmpVec2wRefBARPLOT.full[tmp.names2refBarplot]<-as.vector(wref[match(names(tmpVec2wRefBARPLOT.full),new.names.wRef)])
  
  tmpVec2wRefBARPLOT.full=tmpVec2wRefBARPLOT.full[-which(is.na( tmpVec2wRefBARPLOT.full))]
  
  cat("info for barplot wref \n")
  cat(tmpVec2wRefBARPLOT.full,"\n")
  #tmpVec2wRefBARPLOT.full<-tmpVec2wRefBARPLOT.full[as.hclust(dend.ssY)[3]$order]
  #tmpVec2wHatBARPLOT.full<-tmpVec2wHatBARPLOT.full[as.hclust(dend.ssY)[3]$order]
  #tmpVec2wStartBARPLOT.full<-tmpVec2wStartBARPLOT.full[as.hclust(dend.ssY)[3]$order]
  
  cat("info for barplot wHat \n")
  cat(tmpVec2wHatBARPLOT.full,"\n")
  
  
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
    #labelcolors.row<-c()
    cat("creating labelcolor vector only case set no extras \n")
    labelcolors.row<-rownames(datareduced2plot)
    names(labelcolors.row)<-rep("",length(rownames(datareduced2plot)))
    cat("here we have updated dimension of matrix\n")
    cat(dim(datareduced2plot),"\n")
    cat(labelcolors.row,"\n")
    #selectedSpeciesByRelAbuChangeStartHat,#=diff.vec[[heaString]][[as.character(choosenThresh)]]
    #selectedSpeciesByColSumsThreshRef
   idx.ForHat= which(rownames(datareduced2plot) %in% paste(selectedSpeciesByRelAbuChangeStartHat,'_hat',sep=""))
   cat("here we have subset.hat_shrd and all the other stuff\n")
   subset.hat_shrd=rownames(datareduced2plot)[idx.ForHat][which(rownames(datareduced2plot)[idx.ForHat] %in% hat_shrd)]
   cat("2ssshrd\n")
   cat(subset.hat_shrd,"\n")
   cat("2idx\n")
   cat(idx.ForHat,"\n")
   cat("3rn\n")
   cat(rownames(datareduced2plot)[idx.ForHat],"\n")
   cat("4hsrd\n")
   cat(hat_shrd,"\n")
   cat("5\n")
   cat("end of showing all the other stuff\n")
   #@hat_shrd=colnames(inputdata2VisualFxPCAtraj[[heaString]][["hat.hea.shrd"]])
    #names(labelcolors.row)[which(rownames(datareduced2plot) %in% updated_hat_shrd)]<- "darkolivegreen3"
    names(labelcolors.row)[which(rownames(datareduced2plot)  %in% subset.hat_shrd)]<- "darkolivegreen3"
    #hat_intxtrs = 'gold3',
    
    cat(names(labelcolors.row),"\n")
    cat(subset.hat_shrd,"\n")
    #@hat_spcfc=colnames(inputdata2VisualFxPCAtraj[[heaString]][["hat.hea.spcfc"]])
    #names(labelcolors.row)[which(rownames(datareduced2plot) %in% updated_hat_spcfc)] <- 'blue'
    #idx.1= which(rownames(datareduced2plot) %in% paste(selectedSpeciesByRelAbuChangeStartHat,'_hat',sep=""))
    
    subset.hat_spcfc=rownames(datareduced2plot)[idx.ForHat][rownames(datareduced2plot)[idx.ForHat] %in% hat_spcfc]
    cat(subset.hat_spcfc,"\n")
    names(labelcolors.row)[which(rownames(datareduced2plot)  %in% subset.hat_spcfc)]<- "blue"
    #names(labelcolors.row)[which(rownames(datareduced2plot) %in% hat_xtrs)] <- 'orange'
    #@start_shrd=colnames(inputdata2VisualFxPCAtraj[[heaString]][["start.hea.shrd"]])
    cat(names(labelcolors.row),"\n")
    
    idx.ForStart= which(rownames(datareduced2plot) %in% paste(selectedSpeciesByRelAbuChangeStartHat,'_start',sep=""))
    subset.start_shrd=rownames(datareduced2plot)[idx.ForStart][rownames(datareduced2plot)[idx.ForStart] %in% start_shrd]

    names(labelcolors.row)[which(rownames(datareduced2plot) %in% subset.start_shrd )] <- 'darkgreen'
    #start_intxtrs='salmon',
    cat(names(labelcolors.row),"\n")
    cat(subset.start_shrd,"\n")
    subset.start_spcfc=rownames(datareduced2plot)[idx.ForStart][rownames(datareduced2plot)[idx.ForStart] %in% start_spcfc]
    #@start_spcfc=colnames(inputdata2VisualFxPCAtraj[[heaString]][["start.hea.spcfc"]]) 
    names(labelcolors.row)[which(rownames(datareduced2plot)  %in% subset.start_spcfc)] <- 'navy'
    cat(names(labelcolors.row),"\n")
    cat(subset.start_spcfc,"\n")
    #names(labelcolors.row)[which(rownames(datareduced2plot) %in% start_xtrs)] <- 'gray40' #they were set to zeros when the procedure starts
    
    #@ref_shrd=colnames(inputdata2VisualFxPCAtraj[[heaString]][["ref.shrd"]])
    names(labelcolors.row)[which(rownames(datareduced2plot) %in% updated_ref_shrd)] <- 'limegreen'
    #ref_intxtrs='gold',
    cat(names(labelcolors.row),"\n")
    
    #@ref_spcfc=colnames(inputdata2VisualFxPCAtraj[[heaString]][["ref.spcfc"]])
    names(labelcolors.row)[which(rownames(datareduced2plot) %in% updated_ref_spcfc)] <- 'violet'
    #
    cat(names(labelcolors.row),"\n")
    
    labelcolors.row.nullExtraSpeciesSet<-labelcolors.row
    names(labelcolors.row.nullExtraSpeciesSet)<-names(labelcolors.row)
    
    cat(length(labelcolors.row.nullExtraSpeciesSet),"\n")
    cat(names(labelcolors.row.nullExtraSpeciesSet),"\n")
    cat("end generating labelcolors\n")
    
    datareduced3plot<-datareduced2plot
    
    rownames(datareduced3plot)<- as.vector(newNAMS[stringr::str_split_fixed(rownames(datareduced3plot), "_", 2)[,1]])
    cat("calling hm function for disjoint set\n")
    cat(rownames( datareduced3plot),"\n")
    cat(labelcolors.row.nullExtraSpeciesSet,"\n")
    source("./src/heatmapDisjointBacteriaSet.R")
    
    
    hm.fullORreduced<-heatmapDisjointBacteriaSet(
      indiIDstring,
      datareduced3plot,
      col_fun,
      dend,
      dendcpd,
      labelcolors.row.nullExtraSpeciesSet,
      #ffaces.row,
      row_ha,
      column_ha_bottom,
      
      nClBact=nClBact,
      nClCPDS=nClCPDS
    ) 
    
    
    
  } else if(!is.null(ExtraSpeciesSet)){
    
    cat("creating labelcolor vector that includes extras species to probe \n")
    labelcolors.row=rownames(datareduced2plot)
   
    names(labelcolors.row)[which(rownames(datareduced2plot) %in% hat_shrd)]<- "darkolivegreen3"
    #hat_intxtrs = 'gold3',
    names(labelcolors.row)[which(rownames(datareduced2plot) %in% hat_spcfc)] <- 'blue'
    
    names(labelcolors.row)[which(rownames(datareduced2plot) %in% hat_xtrs)] <- 'orange'
    
    names(labelcolors.row)[which(rownames(datareduced2plot) %in% start_shrd)] <- 'darkgreen'
    #start_intxtrs='salmon',
    names(labelcolors.row)[which(rownames(datareduced2plot) %in% start_spcfc)] <- 'navy'
    names(labelcolors.row)[which(rownames(datareduced2plot) %in% start_xtrs)] <- 'gray40' #they were set to zeros when the procedure starts
    
    names(labelcolors.row)[which(rownames(datareduced2plot) %in% ref_shrd)] <- 'green'
    #ref_intxtrs='gold',
    names(labelcolors.row)[which(rownames(datareduced2plot) %in% ref_spcfc)] <- 'violet'
    #labelcolors.row.nullExtraSpeciesSet<-labelcolors.row
    labelcolors.row.ExtraSpeciesSetYes<-labelcolors.row
    cat(labelcolors.row.ExtraSpeciesSetYes,"\n")
    idxForRef=c(which(names(labelcolors.row.ExtraSpeciesSetYes) == 'green'),
                      which(names(labelcolors.row.ExtraSpeciesSetYes) == 'violet' )
    )
    
    datareduced3plot<-datareduced2plot
    
    rownames(datareduced3plot)<- as.vector(newNAMS[stringr::str_split_fixed(rownames(datareduced2plot), "_", 2)[,1]])
    
    rownames(datareduced3plot)[idxForRef]<- paste('ref_', rownames(datareduced3plot)[idxForRef],sep="" )
    
    cat("calling hm function for disjoint set\n")
    source("./src/heatmapDisjointBacteriaSet.R")
    
    
    hm.fullORreduced<-heatmapDisjointBacteriaSet(
      indiIDstring,
      datareduced3plot,
      col_fun,
      dend,
      dendcpd,
      labelcolors.row.ExtraSpeciesSetYes,
      #ffaces.row,
      row_ha,
      column_ha_bottom,
      
      nClBact=nClBact,
      nClCPDS=nClCPDS
    ) 
    
    
}
######################## LASAGNA PLOT AIMED AT EXPLORING THE GOODNESS OF ALGORITHMIC SOLUTION FOR DISJOINT SETS OF BACTERIA, ONE SET BEING SUBSET OF REFERENCE COMMUNITY, THE OTHER BEING THE ALGORITHMIC SOLUTION OF DECONVOLVE PROCEDURE; THE CODE IN THIS R SCRIPT GENERATE A COMPLEX HEATMAP WITH CENTRAL HEATMAP, LATERAL BARPLOTS AND BOTTOM BARPLOTS; AT THE BOTTOM OF THE HEATMAP THERE ARE TWO BARPLOTS SHOWING ESTIMATED METABOLOME DERIVED FROM ALGORITHMIC SELECTION OF DIGITAL BACTERIA IN PROVIDED DICTIONARY BACTERIA SELECTION CAN BE INSPECT TOGETHER WITH BACTERIA BELONGING TO SET OF REFERENCE MICROBIAL COMMUNITY SO THAT THE USER CAN COMPARE HOW CLOSE OR FAR IS THE OUTPUTTED COMMUNITY RESPECT THE REFERENCE; IN THIS VISUALIZATION OUTPUTTE BACTERIA SET IS A disjoint BACTERIA SET RESPECT MICROBIAL SET CONSTITUTING THE REFERENCE COMMUNITY; THE VALUES OF THE HEATMAP ARE DERIVED FROM PRMT METABOLITE SCORES  MULTIPLIED BY PROCEDURE OUTPUTTED weights; PRMT SCORES ARE AN ENCODING USED TO DERIVE DIGITAL MICROBES AS DICTIONARY OF SINGLE MICROBE METABOLIC POTENTIAL COLLECTION

############################## ROW LABELS COLOR AND FONT#####################################################

################## generate row ANNOTATION (bacteria )
 #@selectedSpeciesByRelAbuChangeStartHat=diff.vec[[heaString]][[as.character(0.09)]]
  
  
  
  #out.list[[indiIDstring]]=list()
  out.list<-hm.fullORreduced
  
  
  return(out.list)
  
}


#draw(hm.disj)
#hm.dsj2rda<- grid.grabExpr(draw(hm.disj,
 #                              heatmap_legend_side="bottom",
  #                             annotation_legend_side="bottom",
   #                            legend_grouping = "original")
    #                      )
