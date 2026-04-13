setwd("~/deconvolve_github_persicomaria/FULL/codechuncks/")
load("./DataRR/CHEMnamsKEGGCMPDwithGlycansWithInv.rda")
load("./DataRR/newNAMSnewNAMSinv.rda")

# indiStringPairs represent here the healthy individuals paired with closest patient prototype base on deconvolution pred err
load("./DataRR/pred_err_matrix.rda")
pred_err_matrix_revB<-pred_err_matrix
PEMB<-pred_err_matrix_revB[paste0("hea",c(1:32)),paste0("pat",c(1:22))]
dim(PEMB)
closestB<-apply(PEMB,1,function(x) names(sort(x))[1])
names(closestB)

indiStringPairs=paste(names(closestB),'_',as.vector(closestB),sep="")

# updating and make it tailored for our computational narrative
indiStringPairs=c(indiStringPairs,"hea27_pat8")

# Assume: indiStringPairs <- c("hea1_pat10", "hea2_pat11", ...)
fileNameListDCVLTN<- setNames(
  paste0("/home/maria/deconvolve_github_persicomaria/FULL/codechuncks/ReverseB_Smat_18Sept2025/dcvltn_WvecRescaled_Smat18Sept2025_", indiStringPairs, ".rda"),
  indiStringPairs
)

# Now use lapply() to process each file and build wVecHeaIndi and also harvest the xtrs selected by the algorith

wVecHeaIndiPlusExtras <- setNames(

  lapply(names(fileNameListDCVLTN), function(ele) {
    fpath <- fileNameListDCVLTN[ele]

    if (!file.exists(fpath)) {
      warning("File not found: ", fpath)
      return(NULL)
    }

    load(fpath)  # loads 'result' into environment

    # === your code block ===
    wHatRevB <- as.vector(result$wHat)
    names(wHatRevB) <- names(result$wHat)

    wStart <- result$wStart
    hat_xtrs <- result$xtrs

    wstart.updated <- c(as.vector(wStart), rep(0, length(hat_xtrs)))
    names(wstart.updated) <- c(names(wStart), hat_xtrs)

    wRef.df <- data.frame(wRef = result$wRef)
    rownames(wRef.df) <- names(result$wRef)

    tmp1 <- merge(wRef.df,
                  cbind(wstart.updated, wHatRevB),
                  by = "row.names", all = TRUE)
    tmp2 <- tmp1[, -1]
    rownames(tmp2) <- tmp1[, 1]

    tmp2[is.na(tmp2)] <- 0  # optionally fill missing values
    tmp3=which(apply((tmp2[,2:3]>0)+0,1,function(y) paste(y, collapse=""))=="01")
    # tmp3 is something like
    #408260  252598  326425  405566  457405  469605  562982
    #50      61      74      86     125     140     198
    # Return the resulting data frame
    return(list(tmp2,tmp3))
  })
  ,names(fileNameListDCVLTN)  # <-- assign names here
)
#

str(wVecHeaIndiPlusExtras)

# with slot [[1]],access to wVec
# with slot [[2]],access to selected xtrs

xtrs_1=names(wVecHeaIndiPlusExtras$hea27_pat6[[2]])
xtrs_2=names(wVecHeaIndiPlusExtras$hea27_pat8[[2]])
setdiff(xtrs_2,xtrs_1)
length(intersect(xtrs_1,xtrs_2))
# 2
# attributed relative abundances
View(wVecHeaIndiPlusExtras$hea27_pat6[[1]][names(wVecHeaIndiPlusExtras$hea27_pat6[[2]]),])

newNAMS["562982"]
#"Gemella_morbillorum"
newNAMS[intersect(xtrs_1,xtrs_2)]
#405566                                             562982
#"Lactobacillus_helveticus_DPC_4571"               "Gemella_morbillorum"

#indiStringPairs <- c("hea1_pat10", "hea1_pat8")

lt <- setNames(
  lapply(indiStringPairs, function(x) {
    eval(parse(text = paste0("names(wVecHeaIndiPlusExtras$", x, "[[2]])")))
  }),
  indiStringPairs
)

str(lt)

### this is easiest
#lt <- setNames(
#  lapply(indiStringPairs, function(x) names(wVecHeaIndiPlusExtras[[x]][[2]])),
#  indiStringPairs
#)
## see the Rscript exploreUpSetR_for_BactPatterns*

#wVecExtras<-lapply(wVecHeaIndi, function(x) which(apply((x[,2:3]>0)+0,1,function(y) paste(y, collapse=""))=="01"))
#which(apply((wVecHeaIndiPlusExtras$hea27_pat6[[1]][,2:3]>0)+0,1,function(y) paste(y, collapse=""))=="01")
#1408260  252598  326425  405566  457405  469605  562982
#50      61      74      86     125     140     198


## systematic access to result2
#names(result2)
#[1] "wSmatStart"               "wSmatHat"                 "wSmatRef"                 "wSmatDiffCateg"           "wStart"
#[6] "wHat"                     "wRef"                     "subgroups"                "finalSelectionOfBacteria" "pcatoolsRes"
#[11] "final_variables_cmpds"

fileNameListProcRes <- setNames(
  paste0("/home/maria/deconvolve_github_persicomaria/FULL/codechuncks/ReverseB_Smat_18Sept2025/proc_res_WvecRescaled_ReverseB_smat18Sept2025_",
         indiStringPairs,
         ".rda"),
  indiStringPairs
)
is.vector(fileNameListProcRes)
as.vector(fileNameListProcRes[1])
names(fileNameListProcRes)
str(fileNameListProcRes)
#Named chr [1:32] "/home/maria/deconvolve_github_persicomaria/FULL/codechuncks/ReverseB_Smat_18Sept2025/proc_res_WvecRescaled_Reve"| __truncated__ ...
#- attr(*, "names")= chr [1:32] "hea1_pat17" "hea2_pat1" "hea3_pat9" "hea4_pat8" ...


######################################## in [[1]] METABOLITES FROM PROC_RES , IN [[2]] METABOLITES FROM EXTRAS FILTERED BY CUTOFF ON ABS PRMT SCORE
library(stringr)
union.cmpds.revB.PlusMetabsFromExtrasFilt.list <- lapply(fileNameListProcRes, function(fpath) {
  if (!file.exists(fpath)) {
    warning("File not found: ", fpath)
    return(NULL)
  }
load(fpath)  # this loads object `result2`
#fpath=paste0("/home/maria/deconvolve_github_persicomaria/FULL/codechuncks/ReverseB_Smat_18Sept2025/proc_res_WvecRescaled_ReverseB_smat18Sept2025_",
#              "hea27_pat6",
#             ".rda",sep="")
#load(paste0("/home/maria/deconvolve_github_persicomaria/FULL/codechuncks/ReverseB_Smat_18Sept2025/proc_res_WvecRescaled_ReverseB_smat18Sept2025_",
           # "hea27_pat6",
            #".rda",sep="")
     #)
#regex="^hea[0-9]+_pat[0-9]+$"
#regex="hea[0-9]+_pat[0-9]+"
#match <- regmatches(fpath, regexpr(regex, fpath))

ele=str_extract(fpath, "hea[0-9]+_pat[0-9]+")
  #View(result2$wSmatHat[,names(wVecHeaIndiPlusExtras$hea27_pat6[[2]])])
cmpds.list.xtrs=apply(result2$wSmatHat[,names(wVecHeaIndiPlusExtras[[ele]][[2]])], 2,function(y)names(which(abs(y) >=1.5)))
union.cmpds.revB.extrasSpecific <- unique(unlist(cmpds.list.xtrs, use.names = FALSE))
  #grep("_hat" ,colnames(result2$wSmatHat))
  return(list(result2$final_variables_cmpds,
              union.cmpds.revB.extrasSpecific))


})


names(union.cmpds.revB.PlusMetabsFromExtrasFilt.list)

union.cmpds.revB.PlusMetabsFromExtrasFilt.list[["hea27_pat6"]][[1]]
union.cmpds.revB.PlusMetabsFromExtrasFilt.list[["hea27_pat6"]][[2]]

lt2 <- setNames(
  lapply(indiStringPairs, function(x) {
    eval(parse(text = paste0("union.cmpds.revB.PlusMetabsFromExtrasFilt.list$", x, "[[2]]")))
  }),
  indiStringPairs
)

lt3 <- setNames(
  lapply(indiStringPairs, function(x) {
    eval(parse(text = paste0("union.cmpds.revB.PlusMetabsFromExtrasFilt.list$", x, "[[1]]")))
  }),
  indiStringPairs
)

unlist(lt3)
cmpds.revB.list<-unique(unlist(lt3, use.names = FALSE))
cmpds.revBxtrs.list<-unique(unlist(lt2, use.names = FALSE))

unlist(lapply(lt2,function(x)length(x)))
#hea1_pat17   hea2_pat1   hea3_pat9   hea4_pat8   hea5_pat9   hea6_pat1   hea7_pat6  hea8_pat10   hea9_pat1
#        4           0           8           2          46          54         133          13          24
#hea10_pat13 hea11_pat18 hea12_pat10  hea13_pat1  hea14_pat1  hea15_pat9 hea16_pat10  hea17_pat1  hea18_pat9
#          0          24           5          13           2           2         105          96          16
#hea19_pat1  hea20_pat9 hea21_pat11 hea22_pat10 hea23_pat11  hea24_pat6  hea25_pat1  hea26_pat8  hea27_pat6
#        79           4           3           2           7         111          50          28         312
#hea28_pat8  hea29_pat8 hea30_pat10  hea31_pat8  hea32_pat8  hea27_pat8
#        13           0           3           0         100         896
union.cmpds.revB.list<-union(cmpds.revB.list,cmpds.revBxtrs.list)

PROC_RES_metabs <- lapply(indiStringPairs, function(nm) {
  union.cmpds.revB.PlusMetabsFromExtrasFilt.list[[nm]][[1]]
})
proc_res_metabs_all <- unique(unlist(PROC_RES_metabs))

from_xtrs_bact_metabs <- lapply(indiStringPairs, function(nm) {
  union.cmpds.revB.PlusMetabsFromExtrasFilt.list[[nm]][[2]]
})

# Flatten into one vector (optional)
from_xtrs_bact_metabs_all <- unique(unlist(from_xtrs_bact_metabs))
# 974 metabolites

overlap_metabs <- intersect(proc_res_metabs_all,from_xtrs_bact_metabs_all)
length(overlap_metabs)   # how many overlap
overlap_metabs           # which KEGG IDs overlap

setdiff_from_xtrs_bact_spec <- setdiff(from_xtrs_bact_metabs_all,proc_res_metabs_all)

a=length(setdiff_from_xtrs_bact_spec)

b=length(intersect(proc_res_metabs_all,from_xtrs_bact_metabs_all))

c=length(union(proc_res_metabs_all,from_xtrs_bact_metabs_all))
c
#974
a+b
a
# 887
b
# 87

#Combine and get unique compounds
#union.cmpds.revB <- union(  )
#length(union.cmpds.revB)

union.cmpds.revB.list
length(union.cmpds.revB.list)# 974

###################################### collect wsmat as input for lasagna plot #############
wsmat.list <- lapply(fileNameListProcRes, function(fpath) {
  if (!file.exists(fpath)) {
    warning("File not found: ", fpath)
    return(NULL)
  }
  load(fpath)  # this loads object `result2`


  # === your code block ===
  colnames(result2$wSmatHat)<-paste0(colnames(result2$wSmatHat),'_hat')
  colnames(result2$wSmatStart)<-paste0(colnames(result2$wSmatStart),'_start')
  colnames(result2$wSmatRef)<-paste0(colnames(result2$wSmatRef),'_ref')

  wSmat<-cbind(result2$wSmatHat, result2$wSmatStart,result2$wSmatRef)


  return(wSmat)


})

names(wsmat.list)
################################################## function definition ###################################################################
ele<-"hea27_pat6"
#dim(wSmat2lasagnaplot[["hea27_pat6"]])
# see at the bottom of this script how to derive this


wSmat<-wsmat.list$hea27_pat6
fpath <- fileNameListDCVLTN[ele] # see at the bottom of this script about how to derive this vector of files paths
load(fpath)
names(result)
#[1] "wRef"       "dRef"       "wHat"       "wStart"     "shrd"       "case.spcfc" "ref.spcfc"  "xtrs"       "kHat"       "dHat"       "dStart"
#[12] "predErr"    "estErr"     "result"
deconvoluteRes<-result
labelText<-"hea27_pat6"
bactList=names(wVecHeaIndiPlusExtras[[ele]][[2]])
cmpds=union(union.cmpds.revB.PlusMetabsFromExtrasFilt.list[["hea27_pat6"]][[1]],
              union.cmpds.revB.PlusMetabsFromExtrasFilt.list[["hea27_pat6"]][[2]])
thresh=0.5

customizeInput2LasagnaPlot <- function(wSmat,#<-wSmat2lasagnaplot$hea27_pat6
                                       deconvoluteRes,#= deconvoluteMAINResultScenario_ReverseB_checkStochasticBis[[heaString]]$resOMP,
                                       cmpds,#=PCAbacteria_allcmpdFromPCsLdgs[[heaString]] #rename to cmpds
                                       #nClBact,#=8#nClBact
                                       #nClCPDS,#=8#nClCPDS
                                       thresh,#=NULL,#=2.5
                                       bactList=NULL,#=bactList
                                       labelText=" ") {
  if(is.null(bactList) && is.null(thresh)) {
    stop("you have to define bactList or threshold")
  }
  #bactList<-NULL

  #if(!is.null(bactList)){
    #stopifnot(nClBact<=length(bactList))
  #}

  stopifnot(length(cmpds)>=4)

  ########### extract relevant info from RESULTS OF DECONVOLUTION PROCEDURE  ##################################################################

  wHat=as.vector(deconvoluteRes$wHat)
  names(wHat)<-names(deconvoluteRes$wHat)
  #which(names(wHat)== "411")

  wstart=deconvoluteRes$wStart
  wref=deconvoluteRes$wRef

  #dref=deconvoluteRes$dRef
  #dHat=deconvoluteRes$dHat
  #str(dHat)
  #dstart=deconvoluteRes$dStart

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

  #finalBactList<-union(finalBactList, names(wVecExtras[[ele]]))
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
  if(length(hat_shrd_diff)==0){hatString_shrd = hat_shrd_diff}else{hatString_shrd = paste(hat_shrd_diff,'_hat',sep="")}

  hatString_spcfc = paste(hat_spcfc_diff,'_hat',sep="")

  if(length(hat_spcfc_diff)==0){hatString_spcfc = hat_spcfc_diff}else{hatString_spcfc = paste(hat_spcfc_diff,'_hat',sep="")}

  if(length(hat_xtrs_diff)==0){hatString_xtrs = hat_xtrs_diff}else{hatString_xtrs = paste(hat_xtrs_diff,'_hat',sep="")}

  startString_shrd =  paste(start_shrd_diff,'_start',sep="")
  startString_spcfc = paste(start_spcfc_diff,'_start',sep="")

  if(length(start_spcfc_diff)==0){startString_spcfc = start_spcfc_diff}else{startString_spcfc = paste(start_spcfc_diff,'_start',sep="")}
  if(length(start_shrd_diff)==0){startString_shrd = start_shrd_diff}else{startString_shrd = paste(start_shrd_diff,'_start',sep="")}

  refString_shrd = paste(ref_shrd_diff,'_ref',sep="")
  if(length(ref_shrd_diff)==0){refString_shrd = ref_shrd_diff}else{refString_shrd = paste(ref_shrd_diff,'_ref',sep="")}

  refString_spcfc = paste(ref_spcfc_diff,'_ref',sep="")
  if(length(ref_spcfc_diff)==0){refString_spcfc = ref_spcfc_diff}else{refString_spcfc = paste(ref_spcfc_diff,'_ref',sep="")}
  finalSelectionOfBactCategories<-list()
  finalSelectionOfBactCategories[["hatString_shrd"]]<-hatString_shrd
  finalSelectionOfBactCategories[["hatString_spcfc"]]<-hatString_spcfc
  finalSelectionOfBactCategories[["hatString_xtrs"]]<-hatString_xtrs
  finalSelectionOfBactCategories[["startString_shrd"]]<-startString_shrd
  finalSelectionOfBactCategories[["startString_spcfc"]]<-startString_spcfc
  finalSelectionOfBactCategories[["refString_shrd"]]<-refString_shrd
  finalSelectionOfBactCategories[["refString_spcfc"]]<-refString_spcfc

  finalSelection=c(hatString_shrd,hatString_spcfc,hatString_xtrs,startString_shrd,startString_spcfc,refString_shrd,refString_spcfc)


  cat("this is the sorted final selection of bacteria\n")
  cat(sort(finalSelection),"\n")

  cat("is there a setdiff?\n")
  cat(length(setdiff(rownames(t(as.matrix(wSmat))),finalSelection)),"\n")
  cat(length(setdiff(finalSelection,rownames(t(as.matrix(wSmat))))),"\n")
  cat(setdiff(finalSelection,rownames(t(as.matrix(wSmat)))),"\n")
  inputData<- t(as.matrix(wSmat))[finalSelection,cmpds]
  #rm(wSmat)
  #inputData[1:5,1:5]
  # DO I NEED THIS ?
  #wstart_diff=wstart[which(names(wstart) %in% finalBactList)]
  #wHat_diff=wHat[which(names(wHat) %in% finalBactList)]
  #wref_diff=wref[which(names(wref) %in% finalBactList)]

  cat("now the size for swmat is:\n")
  cat(dim(inputData),"\n")
  cat("before the size for swmat was:\n")
  cat(dim(t(wSmat)),"\n")

  return(list(inputData,finalSelectionOfBactCategories))

}
ele<-"hea27_pat6"
test1<-customizeInput2LasagnaPlot(wSmat,#<-wSmat2lasagnaplot$hea27_pat6
                                  deconvoluteRes,#= deconvoluteMAINResultScenario_ReverseB_checkStochasticBis[[heaString]]$resOMP,
                                  cmpds,# from proc_res plus metab bact extras specific (up a cutoff on abs prmt score in wsmat)
                                  #nClBact,#=8#nClBact
                                  #nClCPDS,#=8#nClCPDS
                                  thresh=3.5,
                                  bactList=names(wVecHeaIndiPlusExtras[[ele]][[2]]),
                                  labelText="hea27_pat6")
str(test1)
#now the size for swmat is:
#  70 323
#before the size for swmat was:
#  427 4195

#this is the threshold to filter out not changing enough bacteria in start community of case:  0.5

# previous exp with thresh =2.5
#this is the sorted final selection of bacteria
#1408260_hat 252598_hat 326425_hat 405566_hat 411460_hat 411460_ref 411460_start 411470_hat 411470_ref 411470_start 411476_hat 411476_ref 411476_start 411477_hat 411477_ref 411477_start 457405_hat 469605_hat 536231_hat 536231_ref 536231_start 537937_hat 537937_ref 537937_start 562982_hat 649757_hat 649757_ref 649757_start
#is there a setdiff?
#  399
#0

#now the size for swmat is:
#  28 323
#before the size for swmat was:
#  427 4195

library(lsa)
library(circlize)
library(dendextend)
library(ComplexHeatmap)

"%w/o%" <- function(x, y) x[!x %in% y] #--  x without y

source("./src/chmCore.R")
source("./src/colorRampEVA.R")

test1[[2]]

drawLasagna<-function(inputData,
                      finalSelectionOfBactCategories,
                      finalSelectionOfMetabs,
                      deconvoluteRes,
                      nClBact=8,
                      nClCPDS=8,
                      labelText=" "){


  load("~/deconvolve_github_persicomaria/FULL/codechuncks/DataRR/newNAMSnewNAMSinv.rda")
  load("~/deconvolve_github_persicomaria/FULL/codechuncks/Data/CHEMnamsKEGGCMPDwithGlycansWithInv.rda")
  colorsFun=colorRampPalette( c("navy","blue","aquamarine","green","grey50","grey80","white","white","white","yellow","gold","orange","violetred1","magenta","brown"))
  color.palette=colorsFun(n=19)
  #define color functions
  breaks_vec = c(-5000,-1000,-500,-100,-50,-10,-1,-0.1, -0.01, 0, 0.01, 0.1, 1, 10, 50, 100, 500, 1000, 5000)
  define_colFun = colorRamp2(breaks_vec, color.palette)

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


B<-stringr::str_split_fixed(rownames(inputData), "_",2)[,1]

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
                                             "Dref" = define_colFun)#,
                                  #simple_anno_size = unit(0.5, "cm"))#,
                                  #annotation_legend_param = list(legend_direction = "vertical",
                                  # legend_width = unit(2,   "cm"),
                                  # at = seq(from=min(ranges_bottom),to=max(ranges_bottom)),
                                  # labels = as.character(seq(from=min(ranges_bottom),to=max(ranges_bottom))
                                  #)
                                  #)
)

cat("creating labelcolor vector only case set no extras \n")

#hat.idx=grep('_hat',test1[[2]])
#test1[[2]][hat.idx]

#hat.idx=grep('_hat',finalSelectionOfBactCategories)
#finalSelectionOfBactCategories$hatString_shrd
#finalSelectionOfBactCategories$hatString_xtrs

hatString_shrd <-finalSelectionOfBactCategories[["hatString_shrd"]]
hatString_spcfc <-finalSelectionOfBactCategories[["hatString_spcfc"]]
hatString_xtrs <-finalSelectionOfBactCategories[["hatString_xtrs"]]
startString_shrd <-finalSelectionOfBactCategories[["startString_shrd"]]
startString_spcfc <-finalSelectionOfBactCategories[["startString_spcfc"]]
refString_shrd <-finalSelectionOfBactCategories[["refString_shrd"]]
refString_spcfc <-finalSelectionOfBactCategories[["refString_spcfc"]]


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

#ranges<-attr(col_fun,"breaks")

hmD<-Heatmap(
  datareduced3plot,
  name="SWmat values",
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
                       fontsize = 10.0,    # 9.5
                       col =as.vector(labelcolors.row)#labelcolors.row#,
                       #fontface=names(ffaces.row)
  ),
  column_names_gp = gpar(#
    fontsize = 6.4,#8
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
  heatmap_height = unit(24, "cm") ,
  heatmap_legend_param = list(
    legend_direction = "vertical",
    legend_width = unit(6, "cm"),
    #at = breaks_vec,                     # use the same breaks you used for colorRamp2
    #labels = format(breaks_vec, digits = 3, scientific = FALSE)
    at = c(-5000, -1000,-500,-100,-50, -10, 0, 10, 50,100,500, 1000, 5000),
    labels = c("-5000", "-1000","-500", "-100","-50" ,"-10", "0", "10", "50","100", "500","1000", "5000")

  )
  #at = seq(from=-5000,to=5000),
  #labels = as.character( seq(from=-5000,to=5000 )))
)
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

return(hmD)

}

lasagna_hea27_pat6<-drawLasagna(test1[[1]],test1[[2]],deconvoluteRes,8,8)
plot(lasagna_hea27_pat6)
################################# function usage example #################################################################


input2lasagna.list<-list()

input2lasagna.list <- setNames(
  lapply(names(fileNameListProcRes), function(ele) {
    fpath <- fileNameListProcRes[ele]

    if (!file.exists(fpath)) {
      warning("File not found: ", fpath)
      return(NULL)
    }

    load(fpath)  # loads 'result2' into environment

    # === your code block ===
    tmp<-cbind(result2$wSmatStart,result2$wSmatHat,selected_metabolites)

    tmp2<-customizeInput2LasagnaPlot(tmp,selected_bacteria[ele],selected_metabolites[ele])

    # Return the resulting data frame
    return(tmp2)
  })
  ,names(fileNameListProcRes)  # <-- assign names here
)

str(input2lasagna.list)

####################

View(test1[[1]])
names(newNAMSinv)[grep("Roseburia",names(newNAMSinv))]
grep("Roseburia_intestinalis",names(newNAMSinv))
newNAMSinv[95]
View(test1[[1]]["536231_hat",])

############################################# SELECT METABOLITES FOR LASAGNINA PLOT ###############################################################################
################################## FOR EACH INDI WE DERIVE THE UNION OF
#1)DIFFICULT METABOLITES,
#2) DRIVER METABOLITES,
# 3) TRANSITIONN CATEGORY OF INTEREST METABOLITES:


dcvltnResDhatsDrefDiffVecCollectionMetbsNamesTop3 <- setNames(

  lapply(names(fileNameListDCVLTN), function(ele) {
    fpath1 <- fileNameListDCVLTN[ele]

    if (!file.exists(fpath1)) {
      warning("File not found: ", fpath1)
      return(NULL)
    }

    load(fpath1)  # loads 'result' into environment

    # === your code block ===
    dcvltn.tmp1<-result$dHat
    dcvltn.tmp2<-result$dRef

    diff_vec<-abs(dcvltn.tmp2-dcvltn.tmp1)
    names(diff_vec)<-names(result$dHat)

    diff_vec_metabs_top3<-names(sort(diff_vec,decreasing = T))[1:3]


    return(diff_vec_metabs_top3)
  })
  ,names(fileNameListDCVLTN)  # <-- assign names here
)
#

str(dcvltnResDhatsDrefDiffVecCollectionMetbsNamesTop3)


str(fileNameListProcRes)
#Named chr [1:32] "/home/maria/deconvolve_github_persicomaria/FULL/codechuncks/ReverseB_Smat_18Sept2025/proc_res_WvecRescaled_Reve"| __truncated__ ...
#- attr(*, "names")= chr [1:32] "hea1_pat17" "hea2_pat1" "hea3_pat9" "hea4_pat8" ...

############## if you need the union of most important metab in all cohort, all healthy individuals do this #########

Ldgs.cmpds.revB.list <- setNames(

  lapply(names(fileNameListProcRes), function(ele) {
    fpath1 <- fileNameListProcRes[ele]

    if (!file.exists(fpath1)) {
      warning("File not found: ", fpath1)
      return(NULL)
    }

    load(fpath1)  # loads 'result2' into environment


  return(result2$final_variables_cmpds)


})

,indiStringPairs  # <-- assign names here
)

names(Ldgs.cmpds.revB.list)
Ldgs.cmpds.revB.list[["hea3_pat9"]]

inputMetabs2lasagnina <- setNames(

  lapply(indiStringPairs, function(ele) {
    uni <- union(Ldgs.cmpds.revB.list[[ele]],dcvltnResDhatsDrefDiffVecCollectionMetbsNamesTop3[[ele]])


  })
    ,indiStringPairs  # <-- assign names here
  )

names(inputMetabs2lasagnina)
inputMetabs2lasagnina[["hea3_pat9"]]


#Combine and get unique compounds
#union.cmpds.revB <- unique(unlist(union.cmpds.revB.list, use.names = FALSE))
#wSmat<-wsmat.list$hea27_pat6
#fpath <- fileNameListDCVLTN[ele] # see at the bottom of this script about how to derive this vector of files paths
#load(fpath)
#names(result)
#[1] "wRef"       "dRef"       "wHat"       "wStart"     "shrd"       "case.spcfc" "ref.spcfc"  "xtrs"       "kHat"       "dHat"       "dStart"
#[12] "predErr"    "estErr"     "result"
#deconvoluteRes<-result
#labelText<-"hea27_pat6"
#bactList=names(wVecHeaIndiPlusExtras[[ele]][[2]])
#cmpds=union(union.cmpds.revB.PlusMetabsFromExtrasFilt.list[["hea27_pat6"]][[1]],
           # union.cmpds.revB.PlusMetabsFromExtrasFilt.list[["hea27_pat6"]][[2]])
#thresh=0.5

#customizeInput2LasagnaPlot <- function(wSmat,#<-wSmat2lasagnaplot$hea27_pat6
                                    #   deconvoluteRes,#= deconvoluteMAINResultScenario_ReverseB_checkStochasticBis[[heaString]]$resOMP,
                                    #   cmpds,#=PCAbacteria_allcmpdFromPCsLdgs[[heaString]] #rename to cmpds
                                       ##nClBact,#=8#nClBact
                                       ##nClCPDS,#=8#nClCPDS
                                       #thresh,#=NULL,#=2.5
                                       #bactList=NULL,#=bactList
                                       #labelText=" ") {

  #lasagna_hea27_pat6<-drawLasagna(test1[[1]],test1[[2]],deconvoluteRes,8,8)
  #plot(lasagna_hea27_pat6)
  ################################# function usage example #################################################################


input2lasagnina.list<-list()

  input2lasagnina.list <- setNames(
    lapply(names(fileNameListProcRes), function(ele) {
      fpath1 <- fileNameListProcRes[ele]

      if (!file.exists(fpath1)) {
        warning("File not found: ", fpath1)
        return(NULL)
      }
      fpath2 <- fileNameListDCVLTN[ele]
      if (!file.exists(fpath2)) {
        warning("File not found: ", fpath2)
        return(NULL)
      }

      load(fpath1)  # loads 'result2' into environment

      # === your code block ===
      # === your code block ===
      colnames(result2$wSmatHat)<-paste0(colnames(result2$wSmatHat),'_hat')
      colnames(result2$wSmatStart)<-paste0(colnames(result2$wSmatStart),'_start')
      colnames(result2$wSmatRef)<-paste0(colnames(result2$wSmatRef),'_ref')

      wSmat<-cbind(result2$wSmatHat, result2$wSmatStart,result2$wSmatRef)

      rm(result2)

      load(fpath2)# loads 'result' into environment

      tmp2<-customizeInput2LasagnaPlot(wSmat,
                                       result,
                                       inputMetabs2lasagnina[[ele]],
                                       thresh=2.5,
                                       names(wVecHeaIndiPlusExtras[[ele]][[2]]),
                                       labelText=ele)

      # Return the resulting data frame
      return(tmp2)
    })
    ,names(fileNameListProcRes)  # <-- assign names here
  )

str(input2lasagnina.list)

ele<-"hea27_pat6"
View(input2lasagnina.list[[ele]][[1]])
  ####################
fpath2 <- fileNameListDCVLTN[ele]
load(fpath2)
dim(input2lasagnina.list[[ele]][[1]])
length(inputMetabs2lasagnina[[ele]])

# error: number of observations in bottom annotation should be as same as ncol of the matrix.

deconvoluteRes<-result
  lasagna_hea27_pat6<-drawLasagna(input2lasagnina.list[[ele]][[1]],
                                  input2lasagnina.list[[ele]][[2]],
                                  inputMetabs2lasagnina[[ele]],
                                  deconvoluteRes,
                                  8,
                                  8,
                                  labelText="hea27_pat6")
  plot(lasagna_hea27_pat6)
  fileName="new_hea27_pat6_withMetabsFromLdgsAndDifficult_2.5BactThresh.pdf"
  pdf(fileName, width = 24, height = 24)
  plot(lasagna_hea27_pat6)
  dev.off()
  save(lasagna_hea27_pat6,file="hmD_27_6.rda")

  ele<-"hea27_pat8"
  View(input2lasagnina.list[[ele]][[1]])
  ####################
  fpath2 <- fileNameListDCVLTN[ele]
  load(fpath2)
  dim(input2lasagnina.list[[ele]][[1]])
  length(inputMetabs2lasagnina[[ele]])

  # error: number of observations in bottom annotation should be as same as ncol of the matrix.

  deconvoluteRes<-result
  lasagna_hea27_pat8<-drawLasagna(input2lasagnina.list[[ele]][[1]],
                                  input2lasagnina.list[[ele]][[2]],
                                  inputMetabs2lasagnina[[ele]],
                                  deconvoluteRes,
                                  8,
                                  8,
                                  labelText="hea27_pat8")
  #plot(lasagna_hea27_pat6)
  fileName="new_hea27_pat8_withMetabsFromLdgsAndDifficult_2.5BactThresh.pdf"
  pdf(fileName, width = 24, height = 24)
  plot(lasagna_hea27_pat8)
  dev.off()
  save(lasagna_hea27_pat6,file="hmD_27_8.rda")




############################################# IMPORTANT SNIPPETS OF CODE ###############################################################################
################################## if you need to derive the set of indi associated with own closest prototypes , do this:


load("./DataRR/pred_err_matrix.rda")
pred_err_matrix_revB<-pred_err_matrix
PEMB<-pred_err_matrix_revB[paste0("hea",c(1:32)),paste0("pat",c(1:22))]
dim(PEMB)
closestB<-apply(PEMB,1,function(x) names(sort(x))[1])
names(closestB)

indiStringPairs=paste(names(closestB),'_',as.vector(closestB),sep="")

# UPDATING indiStringPairs

############################### CUSTOM ADDING , based on some observation in pca biplot for example ##########
# I am adding "hea27_pat8" because this pair is important in the narrative of the presentation scheduled for 10-11-25

indiStringPairs<-c(indiStringPairs,"hea27_pat8")


########## if you need to access dcvltn result do this ##########
# Assume: indiStringPairs <- c("hea1_pat10", "hea2_pat11", ...)
fileNameListDCVLTN<- setNames(
  paste0("/home/maria/deconvolve_github_persicomaria/FULL/codechuncks/ReverseB_Smat_18Sept2025/dcvltn_WvecRescaled_Smat18Sept2025_", indiStringPairs, ".rda"),
  indiStringPairs
)

########### if you need to access proc res result2 do this ##############

## systematic access to result2
fileNameListProcRes <- setNames(
  paste0("/home/maria/deconvolve_github_persicomaria/FULL/codechuncks/ReverseB_Smat_18Sept2025/proc_res_WvecRescaled_ReverseB_smat18Sept2025_", indiStringPairs, ".rda"),
  indiStringPairs
)
is.vector(fileNameListProcRes)
as.vector(fileNameListProcRes[1])

str(fileNameListProcRes)
#Named chr [1:32] "/home/maria/deconvolve_github_persicomaria/FULL/codechuncks/ReverseB_Smat_18Sept2025/proc_res_WvecRescaled_Reve"| __truncated__ ...
#- attr(*, "names")= chr [1:32] "hea1_pat17" "hea2_pat1" "hea3_pat9" "hea4_pat8" ...

############## if you need the union of most important metab in all cohort, all healthy individuals do this #########
union.cmpds.revB.list <- lapply(fileNameListProcRes, function(fpath) {
  if (!file.exists(fpath)) {
    warning("File not found: ", fpath)
    return(NULL)
  }
  load(fpath)  # this loads object `result2`
  return(result2$final_variables_cmpds)


})
names(union.cmpds.revB.list)
union.cmpds.revB.list[["hea3_pat9"]]
#Combine and get unique compounds
union.cmpds.revB <- unique(unlist(union.cmpds.revB.list, use.names = FALSE))
length(union.cmpds.revB)


############## if you need wVector collection all 3 types from all cohort, all healthy individuals do this #########


wVecHeaIndi <- setNames(

  lapply(names(fileNameListDCVLTN), function(ele) {
    fpath <- fileNameListDCVLTN[ele]

    if (!file.exists(fpath)) {
      warning("File not found: ", fpath)
      return(NULL)
    }

    load(fpath)  # loads 'result' into environment

    # === your code block ===
    wHatRevB <- as.vector(result$wHat)
    names(wHatRevB) <- names(result$wHat)

    wStart <- result$wStart
    hat_xtrs <- result$xtrs

    wstart.updated <- c(as.vector(wStart), rep(0, length(hat_xtrs)))
    names(wstart.updated) <- c(names(wStart), hat_xtrs)

    wRef.df <- data.frame(wRef = result$wRef)
    rownames(wRef.df) <- names(result$wRef)

    tmp1 <- merge(wRef.df,
                  cbind(wstart.updated, wHatRevB),
                  by = "row.names", all = TRUE)
    tmp2 <- tmp1[, -1]
    rownames(tmp2) <- tmp1[, 1]

    tmp2[is.na(tmp2)] <- 0  # optionally fill missing values

    # Return the resulting data frame
    return(tmp2)
  })
  ,names(fileNameListDCVLTN)  # <-- assign names here
)
#

str(wVecHeaIndi)

################################## if you need to derive the collection of all algorithm estimated metabolomes,(indi associated closest prototypes , do this:###############


dcvltnRes2DhatsCollection <- setNames(

  lapply(names(fileNameListDCVLTN), function(ele) {
    fpath <- fileNameListDCVLTN[ele]

    if (!file.exists(fpath)) {
      warning("File not found: ", fpath)
      return(NULL)
    }

    load(fpath)  # loads 'result' into environment

    # === your code block ===
    dcvltn.tmp<-result$dHat


    return(dcvltn.tmp)
  })
  ,names(fileNameListDCVLTN)  # <-- assign names here
)
#

str(dcvltnRes2DhatsCollection)

dHat.heaCollection.mat<-do.call(cbind,dcvltnRes2DhatsCollection)
dim(dHat.heaCollection.mat)
#

dvec_mat<-t(cbind(df,dHat.heaCollection.mat))
dim(dvec_mat) #rows indi , cols metabolites
rownames(dvec_mat)
###################### if you need to derive collection of wsmat do this ############

wSmat2lasagnaplot <- setNames(

  lapply(names(fileNameListProcRes), function(ele) {
    fpath <- fileNameListProcRes[ele]

    if (!file.exists(fpath)) {
      warning("File not found: ", fpath)
      return(NULL)
    }

    load(fpath)  # loads 'result' into environment

    # === your code block ===
    colnames(result2$wSmatHat)<-paste0(colnames(result2$wSmatHat),'_hat')
    colnames(result2$wSmatStart)<-paste0(colnames(result2$wSmatStart),'_start')
    colnames(result2$wSmatRef)<-paste0(colnames(result2$wSmatRef),'_ref')

    wSmat<-cbind(result2$wSmatHat, result2$wSmatStart,result2$wSmatRef)


    return(wSmat)
  })
  ,names(fileNameListProcRes)  # <-- assign names here
)
#

str(wSmat2lasagnaplot)

dim(wSmat2lasagnaplot[["hea27_pat8"]])
dim(wSmat2lasagnaplot[["hea27_pat6"]])

#################### how to visually inspect the collection of embeddings representing the metabolic potential of individuals in Wirbel Cohort before deconvolution #####################
setwd("~/deconvolve_github_persicomaria/FULL/codechuncks/")


load("./DataRR/newSmatrix18Sept2025YesFilterForLowCurrencyMetabNoDupl.rda")
#load("/home/maria/deconvolve_github_persicomaria/SMATpipeline/DataRR/newSmatrix18Sept2025YesFilterForLowCurrencyMetabNoDupl.rda")
dim(SMAT2025lowCurrencyMetabFilteredOut.nodupl)
# [1] 4195  320
range(SMAT2025lowCurrencyMetabFilteredOut.nodupl)
Smat <- SMAT2025lowCurrencyMetabFilteredOut.nodupl#

source("./scripts/d0_Sept9-25deriveDvectors_WirbelCohort.R")
# now we have df (data frame of d vectors)
head(d.vec.ref_start_WvecRescaled)

df<-d.vec.ref_start_WvecRescaled
dim(df)
#[1] 4195   54

range(df)
#[1] -4009.157  5460.581

##################### small example of regex inside grep utility
strings <- c("hea1_pat17", "hea2_pat1", "hea3_pat9", "head_pat1", "hea1_patt2")

regex <- "hea[0-9]+_pat[0-9]+"

matches <- grep(regex, strings, value = TRUE)

matches
#[1] "hea1_pat17" "hea2_pat1"  "hea3_pat9"
############################# if you have a list of file path and want all the substrings pointing to result for a specific individual do this
regex <- "hea[0-9]+_pat[0-9]+"

res <- lapply(fpaths, function(x) regmatches(x, regexpr(regex, x)))

#######################
regex <- "^hea[0-9]+_pat[0-9]+$" ### look here , you have also ^ and $

valid_names <- grep(regex, names(union.cmpds.revB.PlusMetabsFromExtrasFilt.list), value = TRUE)



