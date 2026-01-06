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
source("/home/maria/deconvolve_github_persicomaria/FULL/codechuncks/src/customizeInput2LasagnaPlot.v4.R")
source("/home/maria/deconvolve_github_persicomaria/FULL/codechuncks/src/drawLasagna.v6.R")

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

bactList= c("411477","435590","411470","536231","622312","411476","562982","1408260","326425") #names(wVecHeaIndiPlusExtras[[ele]][[2]])
load("~/deconvolve_github_persicomaria/FULL/codechuncks/DataRR/newNAMSnewNAMSinv.rda")
newNAMS[c("411477","435590","1295826")]
#    411477                   435590                  411470 
#"Parabacteroides_merdae"   "Bacteroides_vulgatus"     "Ruminococcus_gnavus" 

cmpds=result2$final_variables_cmpds#union(union.cmpds.revB.PlusMetabsFromExtrasFilt.list[["hea27_pat6"]][[1]],
#           union.cmpds.revB.PlusMetabsFromExtrasFilt.list[["hea27_pat6"]][[2]])
thresh=0.5

zoomInMetabs<-c("C00024","C01209","C00343","C00025","C00026","C00022","C00092","C00283") # see row 170 (metabs from visual inspection of lollipop indi 27_8)

test1<-customizeInput2LasagnaPlot(wSmat,#<-wSmat2lasagnaplot$hea27_pat6
                                  deconvoluteRes,#= deconvoluteMAINResultScenario_ReverseB_checkStochasticBis[[heaString]]$resOMP,
                                  cmpds,# from proc_res plus metab bact extras specific (up a cutoff on abs prmt score in wsmat)
                                  zoomInMetabs = zoomInMetabs,
                                  #nClBact,#=8#nClBact
                                  #nClCPDS,#=8#nClCPDS
                                  thresh=thresh,
                                  bactList=bactList,#names(wVecHeaIndiPlusExtras[[ele]][[2]]),
                                  labelText=labelText)
str(test1)
library(stringr)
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

lasagna_hea27_pat6<-drawLasagna(test1[[1]],
                                test1[[2]],
                                cmpds,
                                zoomInMetabs = zoomInMetabs,
                                zoomInBacts=bactList,
                                deconvoluteRes,
                                8,
                                8,
                                labelText="hea27_pat6")
#plot(lasagna_hea27_pat6)

fileName="hea27_pat6_withMetabsFromLdgsCustomBacts_0.5BactThresh_ZoomInBactsUpperCaseMetabsZoomIn.pdf"
pdf(fileName, width = 24, height = 28)
plot(lasagna_hea27_pat6)
dev.off()
save(lasagna_hea27_pat6,file="includeZoomInBactsMetabs_hmD_hea27_pat6.rda")

#cmps2lasagna<-read.csv("fromLollipop2csv_metabsSelection_indi27_8.csv")
#setdiff(cmpds,cmps2lasagna[,1])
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
dim(wSmat) # 4195 427
#wSmat<-wSmat2lasagnaplot$hea27_pat6
#ele<-"hea27_pat6"

labelText<-"hea27_pat8"

wSmatDiffCateg_hea27_pat8<-result2$wSmatDiffCateg

#bactList= c("411477","435590") #names(wVecHeaIndiPlusExtras[[ele]][[2]])

cmpds=result2$final_variables_cmpds#union(union.cmpds.revB.PlusMetabsFromExtrasFilt.list[["hea27_pat6"]][[1]],
#           union.cmpds.revB.PlusMetabsFromExtrasFilt.list[["hea27_pat6"]][[2]])

cmpds_hea27_pat8<-cmpds

#which(cmpds_hea27_pat8 == "C00025")#  L-Glutamate; L-Glutamic acid; L-Glutaminic acid; Glutamate
#which(cmpds_hea27_pat8 == "C00343")# <<-Thioredoxin disulfide; Oxidized thioredoxin; Thioredoxin sulfide
#which(cmpds_hea27_pat8 == "C01209")# <<-Malonyl-[acyl-carrier protein]; Malonyl-[acp]
#which(cmpds_hea27_pat8 == "C00026")# 2 Oxoglutarate
#which(cmpds_hea27_pat8 == "C00024")# <<- Acetyl-CoA; Acetyl coenzyme A

#zoomInMetabs<-c("C00024","C01209","C00343","C00025","C00026")


thresh=0.5
hea27_pat8.mat2lasagna<-customizeInput2LasagnaPlot(wSmat,#<-wSmat2lasagnaplot$hea27_pat6
                                  deconvoluteRes_hea27_pat8,#= deconvoluteMAINResultScenario_ReverseB_checkStochasticBis[[heaString]]$resOMP,
                                  cmpds,# from proc_res plus metab bact extras specific (up a cutoff on abs prmt score in wsmat)
                                  zoomInMetabs = zoomInMetabs,
                                  #nClBact,#=8#nClBact
                                  #nClCPDS,#=8#nClCPDS
                                  thresh=thresh,
                                  bactList=bactList,#names(wVecHeaIndiPlusExtras[[ele]][[2]]),
                                  labelText=labelText)
str(hea27_pat8.mat2lasagna)

zoomInMetabs<-union(zoomInMetabs,c("C00041","C04628","C00125","C00083","C05358"))

lasagna_hea27_pat8<-drawLasagna(hea27_pat8.mat2lasagna[[1]],
                                hea27_pat8.mat2lasagna[[2]],
                                cmpds,
                                zoomInMetabs = zoomInMetabs,
                                zoomInBacts=bactList,
                                deconvoluteRes_hea27_pat8,
                                8,
                                8,
                                labelText="hea27_pat8")
#plot(lasagna_hea27_pat6)

fileName="ZoomInMetabsBacts_hea27_pat8_withMetabsFromLdgsCustomBacts_0.5BactThresh.pdf"
pdf(fileName, width = 24, height = 24)
plot(lasagna_hea27_pat8)
dev.off()
save(lasagna_hea27_pat8,file="hmD_hea27_pat8_withZoomInMetabs.rda")

#setdiff(cmpds,cmps2lasagna[,1])
#setdiff(cmps2lasagna[,1],cmpds)
#intersect(cmps2lasagna[,1],cmpds)

################################# function usage example multi indi analysis #################################################################

