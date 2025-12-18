setwd("~/deconvolve_github_persicomaria/FULL/codechuncks/")
load("./DataRR/CHEMnamsKEGGCMPDwithGlycansWithInv.rda")
load("./DataRR/newNAMSnewNAMSinv.rda")
## required libraries for visualization function
library("egg")
library(tidyr)
library(circlize)
library(dplyr)
library(networkD3)

# indiStringPairs represent here the healthy individuals paired with closest patient prototype base on deconvolution pred err
load("./DataRR/pred_err_matrix.rda")
pred_err_matrix_revB<-pred_err_matrix
PEMB<-pred_err_matrix_revB[paste0("hea",c(1:32)),paste0("pat",c(1:22))]
dim(PEMB)
closestB<-apply(PEMB,1,function(x) names(sort(x))[1])
names(closestB)

indiStringPairs=paste(names(closestB),'_',as.vector(closestB),sep="")


## systematic access to result2
fileNameListProcRes <- setNames(
  paste0("/home/maria/deconvolve_github_persicomaria/FULL/codechuncks/ReverseB_Smat_18Sept2025/proc_res_WvecRescaled_ReverseB_smat18Sept2025_",
         indiStringPairs,
         ".rda"),
  indiStringPairs
)
is.vector(fileNameListProcRes)
as.vector(fileNameListProcRes[1])

str(fileNameListProcRes)
#Named chr [1:32] "/home/maria/deconvolve_github_persicomaria/FULL/codechuncks/ReverseB_Smat_18Sept2025/proc_res_WvecRescaled_Reve"| __truncated__ ...
#- attr(*, "names")= chr [1:32] "hea1_pat17" "hea2_pat1" "hea3_pat9" "hea4_pat8" ...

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

proc_res_wSmatStart<-result2$wSmatStart
proc_res_wSmatHat<-result2$wSmatHat

## revised by chatgpt
deriveDshiftsForIndividual <- function(proc_res_wSmatStart, proc_res_wSmatHat, selected_metabolites) {
  
  classify_transition <- function(a, b) {
    if (a == b) {
      return("No change")
    } else if (a < 0 & b < 0) {
      return(ifelse(b > a, "NeglessNeg", "NegmoreNeg"))
    } else if (a < 0 & b >= 0) {
      return(ifelse(b > 0, "NegPos", "Neg0"))
    } else if (a == 0 & b != 0) {
      return(ifelse(b > 0, "0Pos", "0Neg"))
    } else if (a > 0 & b <= 0) {
      return(ifelse(b < 0, "PosNeg", "Pos0"))
    } else if (a > 0 & b > 0) {
      return(ifelse(b >= a, "PosmorePos", "PoslessPos"))
    } else {
      return("Unknown")
    }
  }
  
  wSmatStart.restricted.tmp <- proc_res_wSmatStart[selected_metabolites, ]
  wSmatHat.restricted.tmp <- proc_res_wSmatHat[selected_metabolites, ]
  
  dHat.restricted <- rowSums(wSmatHat.restricted.tmp)
  dStart.restricted <- rowSums(wSmatStart.restricted.tmp)
  
  dShift.cat.tmp <- mapply(classify_transition, dStart.restricted, dHat.restricted)
  names(dShift.cat.tmp) <- names(dStart.restricted)
  
  return(dShift.cat.tmp)
}

#str(deriveDshiftsForIndividual)

selected_metabolites<-union.cmpds.revB

dShift.cat<-list()

dShift.cat <- setNames(
  lapply(names(fileNameListProcRes), function(ele) {
    #ele<-"hea1_pat17"
    fpath <- fileNameListProcRes[ele]
    
    if (!file.exists(fpath)) {
      warning("File not found: ", fpath)
      return(NULL)
    }
    
    load(fpath)  # loads 'result2' into environment
    
    # === your code block ===
    tmp<-deriveDshiftsForIndividual(result2$wSmatStart,result2$wSmatHat,selected_metabolites=selected_metabolites)
    # Return the resulting data frame
    return(tmp)
  })
  ,names(fileNameListProcRes)  # <-- assign names here
)

str(dShift.cat)

#dim(dShift.cat[["hea27_pat6"]])

myDshifts_categorical <- do.call(cbind, dShift.cat)
View(myDshifts_categorical)


# Define custom colors for categories
col_fun <- c("NegmoreNeg" = "navyblue",
             "NeglessNeg" = "royalblue2",
             "0Neg" = "turquoise",
             "Neg0" = "lightblue",
             "PosNeg" = "gold4",
             "Pos0" = "lightyellow",
             "0Pos" = "pink",
             "NegPos" = "gold2",
             "PoslessPos" = "tomato2",
             "PosmorePos" = "darkred",
             "Unknown"= "green",# later white
             "No change"="white")



# Step 1. Ensure your input is a pure matrix
myDshifts_categorical <- as.matrix(myDshifts_categorical)
storage.mode(myDshifts_categorical) <- "character"
# Step 2. Create the ordinal matrix cleanly
ordinal_matrix <- matrix(
  match(myDshifts_categorical, names(col_fun)),
  nrow = nrow(myDshifts_categorical),
  ncol = ncol(myDshifts_categorical),
  dimnames = dimnames(myDshifts_categorical)
)
#View(ordinal_matrix)
# check
sum(is.na(ordinal_matrix))   # should be 0

# compute dist
row_dist <- dist(ordinal_matrix)
col_dist <- dist(t(ordinal_matrix))

# make sure you pass a factor matrix
myDshifts_factor <- matrix(
  factor(as.vector(myDshifts_categorical), levels = names(col_fun)),
  nrow = nrow(myDshifts_categorical),
  ncol = ncol(myDshifts_categorical),
  dimnames = dimnames(myDshifts_categorical)
)

head(myDshifts_factor)

library(ComplexHeatmap)
library(gridExtra)
library(circlize)
library(dendextend)

# plot
myDshifts_factor.bis<-myDshifts_factor
rownames(myDshifts_factor.bis)<-CHEMnamsKEGGCMPD[rownames(myDshifts_factor)]

#is.matrix(myDshifts_factor)
length(unique(as.vector(myDshifts_factor)))

pdf("D_shifts_tCat_hm.pdf", width=7, height=14)
Heatmap(
  myDshifts_factor.bis,
  col = col_fun,
  cluster_rows = TRUE,
  cluster_columns = TRUE,
  clustering_distance_rows = row_dist,
  clustering_distance_columns = col_dist,
  rect_gp = gpar(col = "white"),
  heatmap_legend_param = list(title = "Category")
)
dev.off()

grep("Carbamoyl.phosphate",rownames(myDshifts_factor.bis))
myDshifts_factor[60,]
rownames(myDshifts_factor)[60]
# [1] "C00169" , based on the heatmap in the slide X , presentation in Slovakia

#metabolite_bact_patterns[["PoslessPos"]]$hea8_pat10$met[["C00169"]]
#metabolite_bact_patterns[["Pos0"]]$ `hea1_pat17`$"bac"

fpath <- fileNameListProcRes["hea1_pat17"]
load(fpath)

result2$wSmatDiffCateg["C04261",]
result2$wSmatDiffCateg["C00169",]
 result2$wSmatDiffCateg["C04261",][grep("0Neg",result2$wSmatDiffCateg["C04261",])]
#469616  556263  562982  596315 1256225 1408260 1042402 
#"0Neg"  "0Neg"  "0Neg"  "0Neg"  "0Neg"  "0Neg"  "0Neg"

 #1121101      1125630      1130798      1203611      1256908      1349822       204516       226186 
 #"No change"  "No change"  "No change"  "No change" "PosmorePos"  "No change"  "No change"  "No change" 
 ##2585118       264199        28118        29466       310297       310298       326426       347253 
 #"No change"  "No change" "PoslessPos"  "No change"  "No change"  "No change"  "No change"  "No change" 
 #367928       388919       411460       411461       411462       411463       411464       411473 
 #"No change"  "No change"  "No change"  "No change"  "No change"  "No change"  "No change"  "No change" 
 #411476       411477       411487       411901       411903       428128       435590       445970 
 #"No change"  "No change"  "No change" "PosmorePos"  "No change"  "No change"  "No change"  "No change" 
 #449673       451640       470146       473819       483216       511145       515620       518637 
 #"No change"  "No change"  "No change"  "No change"  "No change"  "No change"  "No change"  "No change" 
 #536231       537011       537012       537937       546273       585394       622312       626939 
 #"No change"  "No change"  "No change"  "No change"  "No change"  "No change"  "No change"  "No change" 
 #657314       657317       658081       658087       665950       679935       680646       702447 
 #"No change"  "No change"  "No change"  "No change"  "No change"  "No change"  "No change" "PosmorePos" 
 #717959       717962       742726       742821       751585       762968       763034       862965 
 #"No change"  "No change"  "No change"  "No change"  "No change"  "No change"       "Pos0"  "No change" 
 #888048       888833       889204       999412       435591       411479       483217       657322 
 #"No change"  "No change"  "No change"  "No change"  "No change" "PosmorePos"  "No change"  "No change" 
 #1122984      1123263      1278306       242619       411465       457405       469599       469602 
 #"No change"  "No change"  "No change"  "No change"  "No change"  "No change"  "No change"  "No change" 
 #469603       469604       469605       469606       469607       469615       469616       469617 
 #"No change"  "No change"  "No change"  "No change"  "No change"  "No change"  "No change"  "No change" 
 #469618       469621       556263       556264       562982       596315       706433       316435 
 #"No change"  "No change"  "No change"  "No change"  "No change"  "No change"  "No change"  "No change" 
 #252598  UP000307517      2100482      1256225       326425       405566      1408260      1042402 
 #"No change"  "No change"  "No change"  "No change"  "No change"  "No change"       "0Pos"       "0Pos"
 tail(myDshifts_factor)
 row_dist
 