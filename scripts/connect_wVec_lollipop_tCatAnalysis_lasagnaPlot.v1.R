#options(warn = -1)
setwd("/home/maria/deconvolve_github_persicomaria/FULL/codechuncks")

## systematic access to result DCVLTN all comb pairs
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
# indi 27_8 and 27_6 sel bact based on inspection of wVec heatmaps

sel_bact_from_wVectHM<-c("411477","435590")


################################# function usage example single indi analysis ###################################
source("/home/maria/deconvolve_github_persicomaria/FULL/codechuncks/src/customizeInput2LasagnaPlot.v1.R")
source("/home/maria/deconvolve_github_persicomaria/FULL/codechuncks/src/drawLasagna.v1.R")

#dim(wSmat2lasagnaplot[["hea27_pat6"]])
# see at the bottom of this script how to derive this

# ele=str_extract(fpath, "hea[0-9]+_pat[0-9]+")
ele<-"hea27_pat6"
fpath <- fileNameListDCVLTN[ele] # see at the bottom of this script about how to derive this vector of files paths
load(fpath)
names(result)
#[1] "wRef"       "dRef"       "wHat"       "wStart"     "shrd"       "case.spcfc" "ref.spcfc"  "xtrs"       "kHat"       "dHat"       "dStart"
#[12] "predErr"    "estErr"     "result"
deconvoluteRes<-result

fpath2 <- fileNameListProcRes[ele] # see at the bottom of this script about how to derive this vector of files paths
load(fpath2)
names(result2)
#[1] "wSmatStart"               "wSmatHat"                 "wSmatRef"                 "wSmatDiffCateg"           "wStart"                  
#[6] "wHat"                     "wRef"                     "subgroups"                "finalSelectionOfBacteria" "pcatoolsRes"             
#[11] "final_variables_cmpds"   

# === your code block ===
colnames(result2$wSmatHat)<-paste0(colnames(result2$wSmatHat),'_hat')
colnames(result2$wSmatStart)<-paste0(colnames(result2$wSmatStart),'_start')
colnames(result2$wSmatRef)<-paste0(colnames(result2$wSmatRef),'_ref')

wSmat<-cbind(result2$wSmatHat, result2$wSmatStart,result2$wSmatRef)
dim(wSmat)
#wSmat<-wSmat2lasagnaplot$hea27_pat6
#ele<-"hea27_pat6"

labelText<-"hea27_pat6"

#wSmat<-wsmat.list$hea27_pat6

bactList= c("411477","435590") #names(wVecHeaIndiPlusExtras[[ele]][[2]])

cmpds=result2$final_variables_cmpds#union(union.cmpds.revB.PlusMetabsFromExtrasFilt.list[["hea27_pat6"]][[1]],
#           union.cmpds.revB.PlusMetabsFromExtrasFilt.list[["hea27_pat6"]][[2]])
thresh=0.5
test1<-customizeInput2LasagnaPlot(wSmat,#<-wSmat2lasagnaplot$hea27_pat6
                                  deconvoluteRes,#= deconvoluteMAINResultScenario_ReverseB_checkStochasticBis[[heaString]]$resOMP,
                                  cmpds,# from proc_res plus metab bact extras specific (up a cutoff on abs prmt score in wsmat)
                                  #nClBact,#=8#nClBact
                                  #nClCPDS,#=8#nClCPDS
                                  thresh=thresh,
                                  bactList=bactList,#names(wVecHeaIndiPlusExtras[[ele]][[2]]),
                                  labelText=labelText)
str(test1)

library(lsa)
library(circlize)
library(dendextend)
library(ComplexHeatmap)

"%w/o%" <- function(x, y) x[!x %in% y] #--  x without y

source("./src/chmCore.R")
source("./src/colorRampEVA.R")

str(test1[[2]])

#deconvoluteRes<-result
#deconvoluteRes$wHat

lasagna_hea27_pat6<-drawLasagna(test1[[1]],test1[[2]],cmpds,deconvoluteRes,8,8,labelText="hea27_pat6")
#plot(lasagna_hea27_pat6)

fileName="new_hea27_pat6_withMetabsFromLdgsCustomBacts_0.5BactThresh.pdf"
pdf(fileName, width = 24, height = 24)
plot(lasagna_hea27_pat6)
dev.off()
save(lasagna_hea27_pat6,file="hmD_hea27_pat6.rda")

cmps2lasagna<-read.csv("fromLollipop2csv_metabsSelection_indi27_8.csv")
setdiff(cmpds,cmps2lasagna[,1])
cmpds_hea27_pat6<-cmpds


######################################################## example 2 ###############################################
ele<-"hea27_pat8"
#View(input2lasagnina.list[[ele]][[1]])
#########  access to result ###########
fpath <- fileNameListDCVLTN[ele]
load(fpath)
#dim(input2lasagnina.list[[ele]][[1]])
#length(inputMetabs2lasagnina[[ele]])
fpath <- fileNameListDCVLTN[ele] # see at the bottom of this script about how to derive this vector of files paths
load(fpath)
names(result)
#[1] "wRef"       "dRef"       "wHat"       "wStart"     "shrd"       "case.spcfc" "ref.spcfc"  "xtrs"       "kHat"       "dHat"       "dStart"
#[12] "predErr"    "estErr"     "result"
deconvoluteRes_hea27_pat8<-result

fpath2 <- fileNameListProcRes[ele] # see at the bottom of this script about how to derive this vector of files paths
load(fpath2)
names(result2)
#[1] "wSmatStart"               "wSmatHat"                 "wSmatRef"                 "wSmatDiffCateg"           "wStart"                  
#[6] "wHat"                     "wRef"                     "subgroups"                "finalSelectionOfBacteria" "pcatoolsRes"             
#[11] "final_variables_cmpds"   

# === your code block ===
colnames(result2$wSmatHat)<-paste0(colnames(result2$wSmatHat),'_hat')
colnames(result2$wSmatStart)<-paste0(colnames(result2$wSmatStart),'_start')
colnames(result2$wSmatRef)<-paste0(colnames(result2$wSmatRef),'_ref')

wSmat<-cbind(result2$wSmatHat, result2$wSmatStart,result2$wSmatRef)
dim(wSmat)
#wSmat<-wSmat2lasagnaplot$hea27_pat6
#ele<-"hea27_pat6"

labelText<-"hea27_pat8"

wSmatDiffCateg_hea27_pat8<-result2$wSmatDiffCateg

bactList= c("411477","435590") #names(wVecHeaIndiPlusExtras[[ele]][[2]])

cmpds=result2$final_variables_cmpds#union(union.cmpds.revB.PlusMetabsFromExtrasFilt.list[["hea27_pat6"]][[1]],
#           union.cmpds.revB.PlusMetabsFromExtrasFilt.list[["hea27_pat6"]][[2]])
thresh=0.5
hea27_pat8.mat2lasagna<-customizeInput2LasagnaPlot(wSmat,#<-wSmat2lasagnaplot$hea27_pat6
                                  deconvoluteRes_hea27_pat8,#= deconvoluteMAINResultScenario_ReverseB_checkStochasticBis[[heaString]]$resOMP,
                                  cmpds,# from proc_res plus metab bact extras specific (up a cutoff on abs prmt score in wsmat)
                                  #nClBact,#=8#nClBact
                                  #nClCPDS,#=8#nClCPDS
                                  thresh=thresh,
                                  bactList=bactList,#names(wVecHeaIndiPlusExtras[[ele]][[2]]),
                                  labelText=labelText)
str(hea27_pat8.mat2lasagna)


lasagna_hea27_pat8<-drawLasagna(hea27_pat8.mat2lasagna[[1]],
                                hea27_pat8.mat2lasagna[[2]],
                                cmpds,
                                deconvoluteRes_hea27_pat8,
                                8,
                                8,
                                labelText="hea27_pat8")
#plot(lasagna_hea27_pat6)

fileName="new_hea27_pat8_withMetabsFromLdgsCustomBacts_0.5BactThresh.pdf"
pdf(fileName, width = 24, height = 24)
plot(lasagna_hea27_pat8)
dev.off()
save(lasagna_hea27_pat8,file="hmD_hea27_pat8.rda")

setdiff(cmpds,cmps2lasagna[,1])
setdiff(cmps2lasagna[,1],cmpds)
intersect(cmps2lasagna[,1],cmpds)

cmpds_hea27_pat8<-cmpds

########################## indi 27_8 with expansion of metabolite set based on summary distance lollipop


cmpds=union(cmpds_hea27_pat8,cmps2lasagna[,1])

cmpds=intersect(cmps2lasagna[,1],rownames(wSmat))


# this: cmps2lasagna[,1] has been taken from file fromLollipop2csv_metabsSelection_indi27_8.csv
thresh=0.5
hea27_pat8.mat2lasagna<-customizeInput2LasagnaPlot(wSmat,#<-wSmat2lasagnaplot$hea27_pat6
                                                   deconvoluteRes_hea27_pat8,#= deconvoluteMAINResultScenario_ReverseB_checkStochasticBis[[heaString]]$resOMP,
                                                   cmpds,# from proc_res plus metab bact extras specific (up a cutoff on abs prmt score in wsmat)
                                                   #nClBact,#=8#nClBact
                                                   #nClCPDS,#=8#nClCPDS
                                                   thresh=thresh,
                                                   bactList=bactList,#names(wVecHeaIndiPlusExtras[[ele]][[2]]),
                                                   labelText=labelText)
str(hea27_pat8.mat2lasagna)


lasagna_hea27_pat8<-drawLasagna(hea27_pat8.mat2lasagna[[1]],
                                hea27_pat8.mat2lasagna[[2]],
                                cmpds,
                                deconvoluteRes_hea27_pat8,
                                8,
                                8,
                                labelText="hea27_pat8")
#plot(lasagna_hea27_pat6)

fileName="METABSsetExpandedByLollipopInspection_hea27_pat8_withMetabsFromLdgsCustomBacts_0.5BactThresh.pdf"
pdf(fileName, width = 34, height = 28)
plot(lasagna_hea27_pat8)
dev.off()
save(lasagna_hea27_pat8,file="hmD_hea27_pat8_metabsSetExpanded.rda")

######################## part of code belonging to derive_dcvlt_proc_res_reverseD.v6.R
load("./DataRR/newSmatrix18Sept2025YesFilterForLowCurrencyMetabNoDupl.rda")
load("./DataRR/probiotics.10.rda")
load("./DataRR/extras_exp1_b_reverse_23bacteria_segata2019_16fusobactAGORA773.rda")
load("./DataRR/tanoue8.rda")
extras.33 <- c(extras_exp1_b_reverse,probiotics)
Smat2 <- SMAT2025lowCurrencyMetabFilteredOut.nodupl[,-which(colnames(SMAT2025lowCurrencyMetabFilteredOut.nodupl) %in% tanoue8)]
dim(Smat2)

setdiff(cmps2lasagna[,1],rownames(Smat2))
which(rownames(Smat2) == "C00013")
######################## part of code belonging to ProcessResults function
# Weighted Smat matrices
wSmatHat <- t(t(Smat[, names(result$wHat)]) * as.vector(result$wHat))
wSmatStart <- t(t(Smat[, names(unpacked$wstart.updated)]) * as.vector(unpacked$wstart.updated))
wSmatRef <- t(t(Smat[, names(unpacked$wRef)]) * as.vector(unpacked$wRef))
wSmat <- cbind(wSmatStart, wSmatHat, wSmatRef)
colnames(wSmat) <- c(paste0(names(unpacked$wHat), "_hat"),
                     paste0(names(unpacked$wstart.updated), "_start"),
                     paste0(names(unpacked$wRef), "_ref"))

subgroups <- .internal_prepare_subgroups(unpacked$shrd,
                                         unpacked$hat_spcfc,
                                         unpacked$ref_spcfc,
                                         unpacked$hat_xtrs,
                                         unpacked$hat_spcfc)
wSmat <- wSmat[, names(subgroups)]

################################# function usage example multi indi analysis #################################################################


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


##################################### draw lasagna ##############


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





















library(ggplot2)
library(ggrepel)
suppressPackageStartupMessages(library(dplyr))
library(tibble)
suppressPackageStartupMessages(library(gridExtra))
library(grid)
suppressPackageStartupMessages(library(ComplexHeatmap))

load("./DataRR/CHEMnamsKEGGCMPDwithGlycansWithInv.rda")
load("./DataRR/newNAMSnewNAMSinv.rda")
load("./DataRR/pred_err_matrix.rda")
load("~/deconvolve_github_persicomaria/cmpd_ko_role_table_combined_version_with_pathways_v6.rdata")


load("./DataRR/my01xtrs")

# or
#my01xtrs<-find_patterns_xtrs_sel(fileNameListDCVLTN, indiStringPairs)
source("./src/find_kmers.R")