
options(warn = -1)
setwd("/home/maria/deconvolve_github_persicomaria/FULL/codechuncks")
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

res_quadruplet<-find_kmers(my01xtrs, k = 4, min_prop = 0.05)
res_quadruplet[["1278306_316435_596315_UP000307517"]]$individuals
#hea11_pat18  hea17_pat1  hea20_pat9 
#11          17          20 
names(res_quadruplet[["1278306_316435_596315_UP000307517"]]$individuals)
#[1] "hea11_pat18" "hea17_pat1"  "hea20_pat9" 

# Which modules are potentially active in this quadruplet of bacteria? (to address this question we use kos based definition...
# if the bacteria has at least one ko belonging to a specific kegg module then that kegg module is considered potentially active

# for which individuals these extras contributed very important metabolites (not present in other bacteria) ?
load("./DataRR/keggModules_detailed_flat.rda")
detailed_flat[[157]][[1]]$ENTRY
#[1] "K21013 K15890 K00128 K10718 K14937"
#> detailed_flat[[558]][[1]]$DEFINITION
#Error in detailed_flat[[558]] : subscript out of bounds

#hea2_pat1  hea8_pat10 hea10_pat13 hea11_pat18  hea20_pat9  hea27_pat8 
#2           8          10          11          20          33

my_fpath<-fileNameListDCVLTN["hea17_pat1"]
load(my_fpath)
names(result)

result$ref.spcfc

fileNameListProcRes <- setNames(
  paste0("/home/maria/deconvolve_github_persicomaria/FULL/codechuncks/ReverseB_Smat_18Sept2025/proc_res_WvecRescaled_ReverseB_smat18Sept2025_",
         indiStringPairs,
         ".rda"),
  indiStringPairs
)
my_fpath_procres<-fileNameListProcRes["hea17_pat1"]
load(my_fpath_procres)

names(result2)
result2$finalSelectionOfBacteria

library(stringr)
idx_my_ref_all_hea17_pat1<-grep("_ref" ,result2$finalSelectionOfBacteria)

#result2$finalSelectionOfBacteria[idx_my_ref_all_hea17_pat1]
my_ref_all_hea17_pat1<-result2$finalSelectionOfBacteria[idx_my_ref_all_hea17_pat1]
my_ref_all_hea17_pat1.bis<-stringr::str_split_fixed(my_ref_all_hea17_pat1,"_",2)[,1]

# I am disappointed, no spcfc bact here:
result2$subgroups[result2$finalSelectionOfBacteria]
intersect(my_ref_all_hea17_pat1.bis,result$ref.spcfc)
# character(0)

# but here yes :)
length(result$ref.spcfc)
#246
head(result$ref.spcfc)
#[1] "1002367" "1006003" "1032069" "1034346" "1035184" "1035196"


####################################### compare ref specific set with xtrs at level of kos and modules     #########################################
# you want to find the xtr bact mimicking the functional potential of ref specific that are difficult to be approached and adjusted

# build kosInkeggModID and cmpdsInkeggModID, see R script workflowGenomesCompare*.R
# starting from structure detailed_flat
# see https://chatgpt.com/c/69206674-f3e4-832d-bb8b-063ba4dd7d8b
load("./DataRR/kosANDcmpdsInEach_KEGG_ModuleID.list.rda")
#load("./DataRR/")
load("~/deconvolve_github_persicomaria/FULL/codechuncks/DataRR/kosbyspe_25816_331.rda")

# step 1
# build or load kosInkeggModID ; it will be a named list: moduleID -> vector of KOs


#kosInkeggModID<-list()
#for(i in 1:557){
  
 # modID<-as.character(detailed_flat[[i]][[1]]$ENTRY)
#  kosInkeggModID[[modID]]<-list()
#  tmp1<-detailed_flat[[i]][[1]]$DEFINITION
  # Extract all KO identifiers (K + 5 digits)
#  tmp2 <- unlist(regmatches(tmp1, gregexpr("K\\d{5}", tmp1)))
#  kosInkeggModID[[modID]]<-tmp2
#}

#length(names(kosInkeggModID))
#head(names(kosInkeggModID))

#kosInkeggModID[["M00168"]]
#kosInkeggModID[["M00006"]]
#[1] "K13937" "K00036" "K19243" "K01057" "K07404" "K00033"
#save(kosInkeggModID,file="./DataRR/kosInEach_KEGG_ModuleID.list.rda")

# step 2
# Reverse mapping: KO -> modules
ko2module <- list()

for (mod in names(kosInkeggModID)) {
  for (ko in kosInkeggModID[[mod]]) {
    ko2module[[ko]] <- unique(c(ko2module[[ko]], mod))
  }
}
head(names(ko2module))
ko2module[["K00600"]]
#[1] "M00140" "M00141" "M00346" "M00532" "M00975"

head(unlist(lapply(ko2module, function(x) length(x))))
#K00844 K12407 K00845 K25026 K00886 K08074 
#     3      2      2      2      2      1 
ko2module[c(1,5,7)]
ko2module[names(ko2module)[c(1,5,7)]]
#$K00844
#[1] "M00001" "M00549" "M01015"

#$K00886
#[1] "M00001" "M00549"

#$K00918
#[1] "M00001" 

kos <- rownames(kosbyspe)
library(hash)
library(stringr)
h <- list()

for (col in colnames(kosbyspe)) {
  
  # KOs present in the column
  present_kos <- kos[kosbyspe[, col] > 0]
  
  # Look up modules for each present KO
  mods <- unique(unlist(ko2module[present_kos], use.names = FALSE))
  
  # Build desired string: "module_KO"
  assoc <- unlist(
    lapply(mods, function(m) paste(m, kosInkeggModID[[m]], sep = "_"))
  )
  #tmp<-stringr::str_split_fixed(assoc, "_",2)[,2]
  #assoc_restricted_kos_completeness_of_bact<- tmp[tmp %in%  present_kos] 
  # store in hash
  h[[col]] <- assoc#assoc_restricted_kos_completeness_of_bact #
}
# the quadruplet of interest: 1278306_316435_596315_UP000307517
str(res_quadruplet)
#$ 469616_556263_562982_596315       :List of 4
#..$ bacteria   : chr [1:4] "469616" "556263" "562982" "596315"
#..$ individuals: Named int [1:3] 1 8 30
#.. ..- attr(*, "names")= chr [1:3] "hea1_pat17" "hea8_pat10" "hea30_pat10"
#..$ count      : int 3
#..$ proportion : num 0.0909

#$ 556263_562982_596315_706433       :List of 4
#..$ bacteria   : chr [1:4] "556263" "562982" "596315" "706433"
#..$ individuals: Named int [1:3] 8 20 30
#.. ..- attr(*, "names")= chr [1:3] "hea8_pat10" "hea20_pat9" "hea30_pat10"
#..$ count      : int 3
#..$ proportion : num 0.0909

# we are focused on this set of 4 bact and on individual hea17_pat1
#res_quadruplet[["1278306_316435_596315_UP000307517"]]$individuals
#hea11_pat18  hea17_pat1  hea20_pat9 
#11          17          20 
#names(res_quadruplet[["1278306_316435_596315_UP000307517"]]$individuals)
#[1] "hea11_pat18" "hea17_pat1"  "hea20_pat9" 


head(h[["1278306"]])
head(h[["316435"]])
head(h[["596315"]])
head(h[["UP000307517"]])
head(h[["1278306"]])
#[1] "M00050_K00088" "M00050_K01951" "M00050_K00942" "M00050_K00940" "M00050_K18533" "M00096_K01662"
#> head(h[["316435"]])
#[1] "M00014_K00012" "M00014_K12447" "M00014_K16190" "M00014_K00699" "M00014_K01195" "M00014_K14756"
#> head(h[["596315"]])
#[1] "M00017_K00928" "M00017_K12524" "M00017_K12525" "M00017_K00133" "M00017_K00003" "M00017_K12524"
#> head(h[["UP000307517"]])
#[1] "M00026_K00765" "M00026_K02502" "M00026_K01523" "M00026_K01496" "M00026_K11755" "M00026_K14152"

head(result$ref.spcfc)
#[1] "1002367" "1006003" "1032069" "1034346" "1035184" "1035188"

head(result$shrd)
#[1] "1035188" "1121101" "1121445" "1203611" "1235789" "1256908"

intersect("411465",result$shrd)
intersect("411465",result$ref.spcfc)

build_presence_matrix <- function(bacteriaA, bacteriaB, h) {
  
  # --- Collect substrings for each category ---
  setA <- unique(unlist(h[bacteriaA], use.names = FALSE))
  setB <- unique(unlist(h[bacteriaB], use.names = FALSE))
  
  # --- Universe of substrings ---
  universe <- sort(unique(c(setA, setB)))
  
  # --- Presence/absence ---
  mat <- data.frame(
    substrings = universe,
    categoryA = as.integer(universe %in% setA),
    categoryB = as.integer(universe %in% setB),
    row.names = universe,
    stringsAsFactors = FALSE
  )
  
  return(mat)
}
pm <- build_presence_matrix(
  bacteriaA = "1002367",# set of ref specific not shared !
  bacteriaB = "UP000307517",
  h = h
)
View(pm)

# generalised ... 3 cat
build_presence_matrix3 <- function(bacteriaA, bacteriaB, bacteriaC, h) {
  
  # Collect union of substrings for each category
  setA <- unique(unlist(h[bacteriaA], use.names = FALSE))
  setB <- unique(unlist(h[bacteriaB], use.names = FALSE))
  setC <- unique(unlist(h[bacteriaC], use.names = FALSE))
  
  # Universe of substrings
  universe <- sort(unique(c(setA, setB, setC)))
  
  # Build 01 presence matrix
  mat <- data.frame(
    substrings = universe,
    A = as.integer(universe %in% setA),
    B = as.integer(universe %in% setB),
    C = as.integer(universe %in% setC),
    row.names = universe,
    stringsAsFactors = FALSE
  )
  
  # Add pattern column like "001", "110", "101", etc.
  mat$pattern <- apply(mat[,c("A","B","C")], 1, paste, collapse = "")
  
  return(mat)
}
pm3 <- build_presence_matrix3(
  bacteriaA = "1002367",# ref specific
  bacteriaB = "UP000307517",# xtrs
  bacteriaC = "1035188",# shared
  h = h
)
View(pm3)

head(pm3,20)
#substrings A B C pattern
#M00001_K00134 M00001_K00134 1 1 1     111
#M00001_K00150 M00001_K00150 1 1 1     111
#M00001_K00844 M00001_K00844 1 1 1     111
#M00001_K00845 M00001_K00845 1 1 1     111
#M00001_K00850 M00001_K00850 1 1 1     111
#M00001_K00873 M00001_K00873 1 1 1     111
#M00001_K00886 M00001_K00886 1 1 1     111
#M00001_K00918 M00001_K00918 1 1 1     111
#M00001_K00927 M00001_K00927 1 1 1     111
#M00001_K01623 M00001_K01623 1 1 1     111
#M00001_K01624 M00001_K01624 1 1 1     111
#M00001_K01689 M00001_K01689 1 1 1     111
#M00001_K01803 M00001_K01803 1 1 1     111
#M00001_K01810 M00001_K01810 1 1 1     111
#M00001_K01834 M00001_K01834 1 1 1     111
#M00001_K06859 M00001_K06859 1 1 1     111
#M00001_K08074 M00001_K08074 1 1 1     111
#M00001_K11389 M00001_K11389 1 1 1     111
#M00001_K11645 M00001_K11645 1 1 1     111
#M00001_K12406 M00001_K12406 1 1 1     111



### choosing 110 pattern, comb of module-ko is in the ref spec and xtrs not in shared bact
# M00169_K01006

load("./DataRR/txID_mod_ko_ec_rn_equation.rda")

head(df_expanded)
df_expanded$EC

# from this script, create_showcase*, we have selected M00169_K01006 (pattern 110 in data frame pm , presence of module in bact from ref spec, bact from xtrs, bact from shared)
# M00169_K01006
#pm3 <- build_presence_matrix3(
#  bacteriaA = "1002367",# ref specific
#  bacteriaB = "UP000307517",# xtrs
#  bacteriaC = "1035188",# shared
#  h = h
#)
idx.modOfInterest<-which(df_expanded[,"module"] == "M00169")
df_restricted<-df_expanded[idx.modOfInterest,]
dim(df_restricted)
idx.kosOfInterest<-which(names(df_restricted$equation) == "K01006")
df_restricted.2<-df_restricted[idx.kosOfInterest,]
dim(df_restricted.2)
#169 5
View(df_restricted.2)
unique(df_restricted.2$equation)
# [[1]]
#[1] "C00002 + C00022 + C00009 <=> C00020 + C00074 + C00013"
# to dos
#inspect transition cat Smat for these metabolites and for the 3 bacteria selected 

result2$wSmatDiffCateg[c("C00002","C00022","C00009","C00020","C00074","C00013"),c("1002367","UP000307517","1035188")]
head(colnames(result2$wSmatDiffCateg))

common<-intersect(c("C00002","C00022","C00009","C00020","C00074","C00013"),rownames(result2$wSmatDiffCateg))
common2<-intersect(c("1002367","UP000307517","1035188"),colnames(result2$wSmatDiffCateg))

result2$wSmatDiffCateg[c("C00022","C00074"),common2]
#    UP000307517 1035188     
#C00022 "0Pos"      "NegmoreNeg"
#C00074 "0Pos"      "PosmorePos"

#C00149  	(S)-Malate
#C00022  	Pyruvate
#C00011  	CO2
#C00074  	Phosphoenolpyruvate

# QUESTION FOR TODAY 11-12-25
# DOES STILL HOLD THE IDEA OF THE HEATMAP WHERE COLUMNS ARE INDI_BACT_CONTRIB AND ROWS KEGG MODULES?
# WHICH VALUES IN EACH CELL OF THE HEATMAP ? PROPORTION OF PRMT SCORE THE BACT CONTRIBUTE WITH ?

#save(df_expanded,file="./DataRR/txID_mod_ko_ec_rn_equation.rda") 

# but it has not rn_info !!!
#save(maps,file="./DataRR/maps_kos2rn2rnInfo.rda")

# from chat in msteams ->C00026 in 411465??? in individual HEA1 to pat 17