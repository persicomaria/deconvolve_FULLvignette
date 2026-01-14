# usage example
#lasagna_hea27_pat6<-drawLasagna(test1[[1]],test1[[2]],deconvoluteRes,8,8)

#inputData=hea27_pat8.mat2lasagna[[1]]
#finalSelectionOfBactCategories=hea27_pat8.mat2lasagna[[2]]
#finalSelectionOfMetabs=cmpds
#zoomInMetabs = zoomInMetabs
#zoomInBacts=bactList
#deconvoluteRes=deconvoluteRes_hea27_pat8
#nClBact=8
#nClCPDS=8
#labelText="hea27_pat8"
drawLasagna<-function(inputData,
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
   #define color functions
  breaks_vec = c(-5000,-1000,-500,-100,-50,-10,-1,-0.1, -0.01, 0, 0.01, 0.1, 1, 10, 50, 100, 500, 1000, 5000)
  a <- 0.01
  symlog <- function(x) sign(x) * log10(1 + abs(x)/a)

  t_breaks <- symlog(breaks_vec)
  t_mat    <- symlog(inputData)

  colorsFun <- colorRampPalette( c("navy","blue","aquamarine","green","grey50","grey80","white","white","white","yellow","gold","orange","violetred1","magenta","brown"))
  color.palette=colorsFun(n=length(breaks_vec))
  define_colFun = colorRamp2(t_breaks, color.palette)
  
  #@ these are required for laterla barplots
  wHat=as.vector(deconvoluteRes$wHat)
  names(wHat)<-names(deconvoluteRes$wHat)
  #which(names(wHat)== "411")
  
  wstart=deconvoluteRes$wStart
  wref=deconvoluteRes$wRef
  
  predErr=round(deconvoluteRes$predErr,2)
  
  dref=deconvoluteRes$dRef#[finalSelectionOfMetabs]
  dHat=deconvoluteRes$dHat#[finalSelectionOfMetabs]
  #str(dHat)
  dstart=deconvoluteRes$dStart#[finalSelectionOfMetabs]
  
  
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
  #boxplot(as.vector(wSmat))
  #save(wSmat,file="wSmat_27_8.rda")
  #log10forPlot<-function(x)
  #{
  #x[which(abs(x)<1e-4)]<-0
  #tmp<-log10(abs(x))
  #tmp[which(tmp=="-Inf")]<-0
  #res<-tmp*sign(x)
  #res<-tmp
  #return(res)
  #}
  #str(dstart)
  
  finalSelectionOfMetabs<-union(finalSelectionOfMetabs,zoomInMetabs)
  
  myDstart<-dstart[finalSelectionOfMetabs]
  
  #dHat<-as.vector(dHat)
  #names(dHat)<-names(dHat)
  myDhat<-dHat[finalSelectionOfMetabs]
  
  myDref<-as.vector(dref)
  names(myDref)<-dimnames(dref)[[1]]
  #names(dref)
  myDref<-myDref[finalSelectionOfMetabs]
  names(myDref)<-finalSelectionOfMetabs
  #log10_myDstart
  #log10_myDstart<-log10forPlot(myDstart)
  #l#og10_myDhat<-log10forPlot(myDhat)
  #log10_myDref<-log10forPlot(myDref)
  
  #log10_inputData<-log10forPlot(inputData)
  cat("apply col_fun to inputData\n")
  log10_inputData<-inputData
  #col_fun<-define_colFun(x=as.vector(log10_inputData))
  cat("apply col_fun to D vectors\n")
  #col_fun_Dboth<-define_colFun(x=c(myDstart,myDhat,myDref))
  col_fun_Dstart=define_colFun(myDstart)
  col_fun_myDhat=define_colFun(myDhat)
  col_fun_myDref=define_colFun(myDref)
  ############################## generate COL ANNOTATION (METABOLITES OF THE METABOLIC POTENTIAL OF TWO MICROBIAL CONSORTIA, THE SOLUTION CONSORTIUM AND THE REFERENCE CONSORTIUM )
  #column_ha_bottom = columnAnnotation(
  # "Dstart" = myDstart,
  #"Dhat"   = myDhat,
  #"Dref"   = myDref,
  #col = list("Dstart" = col_fun, "Dhat" = col_fun, "Dref" = col_fun)
  #)
  #ranges_bottom<-attr(col_fun,"breaks")
  column_ha_bottom=columnAnnotation("Dstart"=myDstart,
                                    "Dhat"=myDhat,
                                    "Dref"=myDref,
                                    col = list("Dstart"= define_colFun,#col_fun_Dstart,
                                               "Dhat" = define_colFun,
                                               "Dref" = define_colFun),
                                    #simple_anno_size = unit(0.5, "cm"))#,
                                    #annotation_legend_param = list(legend_direction = "vertical",
                                    # legend_width = unit(2,   "cm"),
                                    # at = seq(from=min(ranges_bottom),to=max(ranges_bottom)),
                                    # labels = as.character(seq(from=min(ranges_bottom),to=max(ranges_bottom))
                                    #)
                                    #)
     show_legend=FALSE

  )

# VISUALIZE BACT ROW LABELS with COLOR CODE , FONTS , LABEL SIZE , UPPER LETTERS 
  cat("creating labelcolor vector only case set no extras \n")
  
  # this was the order in customizedInput function: finalSelection=c(
  #hatString_shrd,
  #hatString_spcfc,
  #hatString_xtrs,
  #startString_shrd,
  #startString_spcfc,
  #refString_shrd,
  #refString_spcfc)
  
  hatString_shrd <-finalSelectionOfBactCategories[["hatString_shrd"]]
  hatString_spcfc <-finalSelectionOfBactCategories[["hatString_spcfc"]]
  hatString_xtrs <-finalSelectionOfBactCategories[["hatString_xtrs"]]
  startString_shrd <-finalSelectionOfBactCategories[["startString_shrd"]]
  startString_spcfc <-finalSelectionOfBactCategories[["startString_spcfc"]]
  refString_shrd <-finalSelectionOfBactCategories[["refString_shrd"]]
  refString_spcfc <-finalSelectionOfBactCategories[["refString_spcfc"]]
  
  setA<-stringr::str_split_fixed(c(
          hatString_shrd,
          hatString_spcfc,
          hatString_xtrs,
          startString_shrd,
          startString_spcfc,
          refString_shrd,
          refString_spcfc),"_",2)[,1]
  
  setB<-zoomInBacts
  
  overlap <- intersect(setB, setA)
  
  myIDXtoupper<-which(setA %in% overlap)
  
    
    labelcolors.row<-rep("white",nrow(t_mat))
    names(labelcolors.row)<-rownames(t_mat)
    labelcolors.row[hatString_shrd]<-"darkolivegreen3"
    labelcolors.row[hatString_spcfc]<- "blue"
    labelcolors.row[hatString_xtrs]<-"orange"
    labelcolors.row[startString_shrd]<-'darkgreen'
    labelcolors.row[startString_spcfc]<-'navy'
    labelcolors.row[refString_shrd]<-'limegreen'
    labelcolors.row[refString_spcfc]<-'violet'
   
  labelfont.row <- rep("plain", nrow(t_mat))
  names(labelfont.row) <- rownames(t_mat)
  labelfont.row[overlap] <- "bold"   # or "italic"
  
  # baseline fontsize
  labelfontsize.row <- rep(10.0, nrow(t_mat))
  names(labelfontsize.row) <- rownames(t_mat)
  labelfontsize.row[overlap] <- 12.0
  
  
  datareduced3plot<-t_mat
  rownames(datareduced3plot)<- paste0(as.vector(newNAMS[stringr::str_split_fixed(rownames(datareduced3plot), "_", 2)[,1]]),"_", stringr::str_split_fixed(rownames(datareduced3plot), "_", 2)[,2])
  
  rowlabels <- rownames(datareduced3plot)
  rowlabels[myIDXtoupper] <- toupper(rowlabels[myIDXtoupper])
  
  ####### VISUALIZE METABOLITES with color code
  labelcolors.col<-rep("black",ncol(t_mat))
  names(labelcolors.col)<-colnames(t_mat)
  labelcolors.col[zoomInMetabs]<-"red"
  
  newBothLabelsChemicals=paste(colnames(datareduced3plot),CHEMnamsKEGGCMPD[colnames(datareduced3plot)],sep = '_')
  colnames(datareduced3plot)<-newBothLabelsChemicals
  
  #ranges<-attr(col_fun,"breaks")
  
  hmD1<-Heatmap(
    t_mat,
    name="PRMT scores",
    col=define_colFun,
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
                         fontsize = labelfontsize.row,#10.0,    # 9.5
                         col =as.vector(labelcolors.row),
                         fontface = labelfont.row
                         #labelcolors.row#,
                         #fontface=names(ffaces.row)
    ),
    row_labels = rowlabels, 
    column_names_gp = gpar(#
      fontsize = 6.4,#8
      #col = 'black'
      col =as.vector(labelcolors.col)
    ),
    rect_gp = gpar(col = "black",lw=0.1),
    na_col = "grey70",
    show_row_names = TRUE,
    row_names_side="left",
    show_heatmap_legend = TRUE,
    column_names_rot = 45,
    left_annotation = row_ha,
    bottom_annotation  = column_ha_bottom,
    heatmap_height = unit(28, "cm") ,
    heatmap_legend_param = list(
      legend_direction = "vertical",
      legend_width = unit(6, "cm"),
     at = t_breaks,                 # positions in transformed space
   labels = as.character(breaks_vec)  # labels in original space
      
    )
    #at = seq(from=-5000,to=5000),
    #labels = as.character( seq(from=-5000,to=5000 )))
  )
  #("_ref",rownames(datareduced3plot)
  
  
  factorCategories<-factor(sapply(stringr::str_split(rownames(datareduced3plot), "_"),function(x) x[length(x)]),levels = c("start","hat","ref"))
   
  
  #hmD
  #fileName="new_hea27_pat6_withMetabsFromLdgsAndExtras_3.5BactThresh.pdf"
  #pdf(fileName, width = 24, height = 24)
  #plot(hmD)
  #dev.off()
  #save(hmD,file="hmD_27_6.rda")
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
  
  hmD2<-Heatmap(
    t_mat,
    name="PRMT scores",
    col=define_colFun,
    #na_col = "black",
    column_title = paste0(labelText,'_predErr',predErr,sep=""),
    column_title_gp = gpar(fontsize = 20, fontface = "bold"),
    
    row_split = factorCategories,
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
                         fontsize = labelfontsize.row,#10.0,    # 9.5
                         col =as.vector(labelcolors.row),
                         fontface = labelfont.row
                         #labelcolors.row#,
                         #fontface=names(ffaces.row)
    ),
    row_labels = rowlabels, 
    column_names_gp = gpar(#
      fontsize = 6.4,#8
      #col = 'black'
      col =as.vector(labelcolors.col)
    ),
    rect_gp = gpar(col = "black",lw=0.1),
    na_col = "grey70",
    show_row_names = TRUE,
    row_names_side="left",
    show_heatmap_legend = TRUE,
    column_names_rot = 45,
    left_annotation = row_ha,
    bottom_annotation  = column_ha_bottom,
    heatmap_height = unit(28, "cm") ,
    heatmap_legend_param = list(
      legend_direction = "vertical",
      legend_width = unit(6, "cm"),
      #at = breaks_vec,                     # use the same breaks you used for colorRamp2
      #labels = format(breaks_vec, digits = 3, scientific = FALSE)
      at = t_breaks,                 # positions in transformed space
   labels = as.character(breaks_vec)  # labels in original space
    )
    #at = seq(from=-5000,to=5000),
    #labels = as.character( seq(from=-5000,to=5000 )))
  )
  
  
  fileName=paste(labelText,'_lasagnaPlotNewDesignSetCategoriesAsFactor.pdf',sep="")#"new_ZoomInMetabsBacts_hea27_pat8_withMetabsFromLdgsCustomBacts_0.5BactThresh.pdf"
  pdf(fileName, width = 24, height = 24)
  plot(hmD2)
  dev.off()
  return(list(hmD1=hmD1,hmD2=hmD2))
  
}
