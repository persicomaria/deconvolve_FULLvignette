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

################################################### union of metabs  #################################################

fromLdgs.cmpds.revB.list <- lapply(fileNameListProcRes, function(fpath) {
  if (!file.exists(fpath)) {
    warning("File not found: ", fpath)
    return(NULL)
  }
  load(fpath)  # this loads object `result2`
  return(result2$final_variables_cmpds)
  
  
})
names(fromLdgs.cmpds.revB.list)
fromLdgs.cmpds.revB.list[["hea3_pat9"]]

dcvltnRes2tCatCollection <- setNames(
  
  lapply(names(fileNameListProcRes), function(ele) {
    fpath <- fileNameListProcRes[ele]
    
    if (!file.exists(fpath)) {
      warning("File not found: ", fpath)
      return(NULL)
    }
    
    load(fpath)  # loads 'result' into environment
    
    # === your code block ===
    dcvltn.tmp<-result2$wSmatDiffCateg
    
    
    return(dcvltn.tmp)
  })
  ,names(fileNameListProcRes)  # <-- assign names here
)
#

str(dcvltnRes2tCatCollection)

dcvltnRes2tCatCollection$hea1_pat17[1:6, 1:6]
dcvltnRes2tCatCollection$hea1_pat17["C00169", 1:6]

cohort_wirbel<-dcvltnRes2tCatCollection

cohort_wirbel$hea1_pat17[1:6, 1:6]
#        1121101      1125630     1130798 1203611      1256908      1349822
#C00021 "PosmorePos" "Pos0"      "Pos0"  "PosmorePos" "PosmorePos" "PosmorePos"
#C00014 "PosmorePos" "Pos0"      "Pos0"  "PosmorePos" "PosmorePos" "PosmorePos"
#C00019 "NegmoreNeg" "Neg0"      "Neg0"  "NegmoreNeg" "NegmoreNeg" "NegmoreNeg"
#C00024 "NegmoreNeg" "Neg0"      "Neg0"  "NegmoreNeg" "NegmoreNeg" "NegmoreNeg"
#C00031 "PosmorePos" "Pos0"      "Pos0"  "PosmorePos" "PosmorePos" "PosmorePos"
#C00221 "PosmorePos" "No change" "Pos0"  "PosmorePos" "PosmorePos" "PosmorePos"

#step1
library(hash)

build_metab_bact_hashes <- function(mat, tCat) {
  
  idx <- which(mat == tCat, arr.ind = TRUE)
  
  h_metab <- hash()
  h_bact  <- hash()
  
  if (nrow(idx) == 0) {
    return(list(met = h_metab, bac = h_bact))
  }
  
  mets <- rownames(mat)[idx[, 1]]
  bacs <- colnames(mat)[idx[, 2]]
  
  for (i in seq_along(mets)) {
    met <- mets[i]
    bac <- bacs[i]
    
    h_metab[[met]] <- sort(unique(c(h_metab[[met]], bac)))
    h_bact[[bac]]  <- sort(unique(c(h_bact[[bac]], met)))
  }
  
  list(met = h_metab, bac = h_bact)
}


# step2
build_category <- function(cohort_wirbel, tCat) {
  res <- setNames(vector("list", length(cohort_wirbel)),
                  names(cohort_wirbel))
  
  for (nam in names(cohort_wirbel)) {
    res[[nam]] <- build_metab_bact_hashes(cohort_wirbel[[nam]], tCat)
  }
  
  res
}
# step3
tcats <- c(
  "No change","NeglessNeg","NegmoreNeg","NegPos","Neg0",
  "0Pos","0Neg","PosNeg","Pos0","PosmorePos","PoslessPos","Unknown"
)

metabolite_bact_patterns <- setNames(
  vector("list", length(tcats)), tcats
)

# STEP 4 BUT before running this , go to the faster version : # faster version at row 212
for (tCat in tcats) {
  metabolite_bact_patterns[[tCat]] <- build_category(cohort_wirbel, tCat)
}

metabolite_bact_patterns[["0Pos"]]$hea1_pat17$met[["C00169"]]
#[1] "1122984" "469616"  "556263"  "562982"  "596315"

metabolite_bact_patterns$NeglessNeg$hea1_pat17$met[["C00169"]]
#[1] "347253" "411460" "451640" "536231" "622312" "626939" "657317" "658081"

metabolite_bact_patterns[["Neg0"]]$ `hea1_pat17`$"bac"
#<hash> containing 14 key-value pair(s).
#1125630 : C00019 C00024 C00026 C00029 C00051 C00091 C00092 C00201 C04261
#1130798 : C00019 C00024 C00026 C00029 C00064 C00092 C00162 C00201 C01209 C04261
#204516 : C00019 C00022 C00024 C00026 C00029 C00064 C00092 C00139 C00201 C01209

metabolite_bact_patterns[["Neg0"]]$ `hea1_pat17`$"met"
#C00342 : 411463 585394
#C00390 : 518637
#C01132 : 518637
#C01209 : 1130798 204516  310297  310298  411463  435590  518637  546273  585394  763034  862965  889204 
#C04261 : 1125630 1130798 411463  511145  518637  585394  862965  889204 

metabolite_bact_patterns[["PosmorePos"]][["hea1_pat17"]]$"met"[["C00169"]] # CARBAMYL PHOSPHATE
#[#1] "1121101" "1203611" "1349822" "226186"  "411476"  "411477"  "411479"  "411901"  "428128"  "435591" 
#[#11] "449673"  "473819"  "483216"  "483217"  "537011"  "537012"  "537937"  "679935"  "702447"  "742726" 
#[21] "742821"  "751585"  "762968" 

metabolite_bact_patterns[["0Neg"]][["hea1_pat17"]]$"met"[["C04261"]]

# [1] "1042402" "1256225" "1408260" "469616"  "556263"  "562982"  "596315" 


# step4
saveRDS(metabolite_bact_patterns, file = "metabolite_bact_patterns.rds")
# step 5 , later, eventually 
#metabolite_bact_patterns <- readRDS("metabolite_bact_patterns.rds")

stopifnot(
  has.key("C00169",
          metabolite_bact_patterns[["PosmorePos"]][["hea1_pat17"]]$met
  )
)

metabolite_bact_patterns[["PosmorePos"]][["hea1_pat17"]]$met[["C00169"]]
#[1] "1121101" "1203611" "1349822" "226186"  "411476"  "411477"  "411479"  "411901"  "428128"  "435591" 
#[11] "449673"  "473819"  "483216"  "483217"  "537011"  "537012"  "537937"  "679935"  "702447"  "742726" 
#[21] "742821"  "751585"  "762968" 

check_symmetry <- function(obj, tCat, nam) {
  met <- obj[[tCat]][[nam]]$met
  bac <- obj[[tCat]][[nam]]$bac
  
  for (m in keys(met)) {
    for (b in met[[m]]) {
      if (!has.key(b, bac) || !(m %in% bac[[b]])) {
        stop("Asymmetry detected: ", m, " / ", b)
      }
    }
  }
}

check_symmetry(metabolite_bact_patterns,"PosmorePos","hea1_pat17")

#       row col
#C00169 136   1
#C00169 136   4
#C00169 136   6
#C00169 136   8
#C00169 136  25
#C00169 136  26
#C00169 136  28
##idx[,1]

# faster version 
#library(hash)

build_metab_bact_hashes_fast <- function(mat, tCat) {
  
  idx <- which(mat == tCat, arr.ind = TRUE)
  
  h_metab <- hash()
  h_bact  <- hash()
  
  if (nrow(idx) == 0) {
    return(list(met = h_metab, bac = h_bact))
  }
  
  mets <- rownames(mat)[idx[, 1]]
  bacs <- colnames(mat)[idx[, 2]]
  
  ## ---- group metabolite -> bacteria (vectorized)
  met_groups <- split(bacs, mets)
  met_groups <- lapply(met_groups, function(x) sort(unique(x)))
  
  ## ---- group bacteria -> metabolite
  bac_groups <- split(mets, bacs)
  bac_groups <- lapply(bac_groups, function(x) sort(unique(x)))
  
  ## ---- assign once per key
  for (m in names(met_groups)) h_metab[[m]] <- met_groups[[m]]
  for (b in names(bac_groups)) h_bact[[b]]  <- bac_groups[[b]]
  
  list(met = h_metab, bac = h_bact)
}

build_category_fast <- function(cohort_wirbel, tCat) {
  res <- setNames(vector("list", length(cohort_wirbel)),
                  names(cohort_wirbel))
  
  for (nam in names(cohort_wirbel)) {
    res[[nam]] <- build_metab_bact_hashes_fast(cohort_wirbel[[nam]], tCat)
  }
  
  res
}

tcats <- c(
  "No change","NeglessNeg","NegmoreNeg","NegPos","Neg0",
  "0Pos","0Neg","PosNeg","Pos0","PosmorePos","PoslessPos","Unknown"
)

metabolite_bact_patterns <- setNames(vector("list", length(tcats)), tcats)

for (tCat in tcats) {
  metabolite_bact_patterns[[tCat]] <- build_category_fast(cohort_wirbel, tCat)
}

has.key(
  "C00169",
  metabolite_bact_patterns[["PosmorePos"]][["hea1_pat17"]]$met
)
# TRUE


#@@@
metabolite_bact_patterns[["PoslessPos"]]$ `hea1_pat17`$"met"   

metabolite_bact_patterns[["PosmorePos"]]$ `hea1_pat17`$"met"[["C00169"]]   
#[1] "1121101" "1203611" "1349822" "226186"  "411476"  "411477"  "411479"  "411901"  "428128"  "435591" 
#[11] "449673"  "473819"  "483216"  "483217"  "537011"  "537012"  "537937"  "679935"  "702447"  "742726" 
#[21] "742821"  "751585"  "762968"

metabolite_bact_patterns[["PoslessPos"]]$ `hea1_pat17`$"bac"
#<hash> containing 19 key-value pair(s).
#2585118 : C00014 C00021 C00025 C00027 C00031 C00033 C00073 C00091 C00124 C00138 C00140 C00162 C00221 C00342 C00390 C00620 C00672 C01132 C05198
#28118 : C00014 C00021 C00022 C00025 C00027 C00031 C00033 C00051 C00073 C00091 C00124 C00138 C00140 C00162 C00221 C00270 C00342 C00390 C00620 C00672 C01132 C05198


############# INSPECTING THE HASHES ##########################################
#library(hash)

# x: the full metabolite_bact_patterns list
# query: the compound or bacterial ID to search
# type: "met" or "bac" — determines which slot to search
find_in_patterns <- function(x, query, type = c("met", "bac")) {
  
  type <- match.arg(type)
  
  results <- do.call(rbind, lapply(names(x), function(cat) {
    cat_hashes <- x[[cat]]
    
    do.call(rbind, lapply(names(cat_hashes), function(pattern) {
      h <- cat_hashes[[pattern]][[type]]
      if (has.key(query, h)) {
        data.frame(
          category = cat,
          pattern  = pattern,
          slot     = type,
          stringsAsFactors = FALSE
        )
      } else {
        NULL
      }
    }))
    
  }))
  
  # Return empty data frame if nothing found
  if (is.null(results)) {
    return(data.frame(category=character(),
                      pattern=character(),
                      slot=character(),
                      stringsAsFactors=FALSE))
  } else {
    return(results)
  }
}

scan_output<-find_in_patterns(metabolite_bact_patterns, "C00169", type = "met")
View(scan_output)
#     category     pattern slot
#1   No change  hea8_pat10  met
#2   No change hea30_pat10  met
#3  NeglessNeg  hea8_pat10  met
#4  NeglessNeg hea30_pat10  met
#5  NegmoreNeg  hea8_pat10  met
#6  NegmoreNeg hea30_pat10  met
#7        Neg0  hea8_pat10  met
#8        Neg0 hea30_pat10  met
#9        0Pos  hea8_pat10  met
#10       0Pos hea30_pat10  met
#11       0Neg  hea8_pat10  met
#12       0Neg hea30_pat10  met
#13       Pos0  hea8_pat10  met
#14       Pos0 hea30_pat10  met
#15 PosmorePos  hea8_pat10  met
#16 PosmorePos hea30_pat10  met
#17 PoslessPos  hea8_pat10  met
#18 PoslessPos hea30_pat10  met

metabolite_bact_patterns[["PoslessPos"]]$ `hea32_pat8`$"met"[["C00169"]]  
