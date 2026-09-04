setwd("~/deconvolve_github_persicomaria/SMATpipeline/")
load("./DataRR/kosbyspe_25816_331.rda")
load("./DataRR/ko_cmpd_matrix_with_pathways-18-9-2025.rdata)#load("./DataRR/newEMM.rda")
dim(ko_cmpd_matrix)
#17-9-25 [1] 7940 7158; 8-9-25 [1] 6893 6392 #20-8-2025  [1] 5698 5357 [1] 28 July 2025 7934 7136
ko_cmpd_matrix[1:5,1:5]
# 17-9-25
#  ko_cmpd_matrix[1:5,1:5]
#        C00001 C00002 C00003 C00004 C00005
#K00001     -1      0    -18     18      1
#K00002      0      0      0      0      7
#K00003      0      0     -1      1      1
#K00004      0      0     -2      2      0
#K00005      0      0     -3      3      0

# 20-8
#        C00001 C00002 C00003 C00004 C00005
#K00001      0      0     -2      2      0
#K00002      0      0      0      0      1
#K00003      0      0     -1      1      1
#K00004      0      0     -2      2      0
#K00005      0      0     -1      1      0

max(ko_cmpd_matrix,na.rm =T)
#NA with option na.rm =T it is 56
# 8-9-25 58 #20-8-2025-> 97 # 40

summary(ko_cmpd_matrix)[1:6,1:5]
#    C00001              C00002             C00003             C00004             C00005        
#Min.   :-33.00000   Min.   :-33.0000   Min.   :-25.0000   Min.   :-12.0000   Min.   :-45.0000  
#1st Qu.: -1.00000   1st Qu.:  0.0000   1st Qu.:  0.0000   1st Qu.:  0.0000   1st Qu.:  0.0000  
#Median :  0.00000   Median :  0.0000   Median :  0.0000   Median :  0.0000   Median :  0.0000  
#Mean   : -0.08893   Mean   : -0.3184   Mean   : -0.1425   Mean   :  0.1368   Mean   : -0.1087  
#3rd Qu.:  0.00000   3rd Qu.:  0.0000   3rd Qu.:  0.0000   3rd Qu.:  0.0000   3rd Qu.:  0.0000  
#Max.   : 58.00000   Max.   :  4.0000   Max.   : 12.0000   Max.   : 25.0000   Max.   : 17.0000 

sumCoefInAllkos=colSums(ko_cmpd_matrix)
length(which(sumCoefInAllkos > 30))
#17-9-25, 41 ; 8-9-25 [1] 61
#20-8-2025-> [1] 366
#28 July 2025-> 39: number of metabolites that are at left side of reaction equation and that associated with more than 30 kos 
length(which(sumCoefInAllkos < -30))
#17-9-25 64; 8-9-25 74
#20-8-2025 #[1] 43: number of metabolites that are at right side of reaction equation and that are associated with more than 30 kos
length(which(sumCoefInAllkos < -10))
#8-9-25 175

# what if I filter them out as recommended in some publications?
#ko_cmpd_matrix.filteredOutCurrencyMetab<-ko_cmpd_matrix[,-c(which(sumCoefInAllkos > 30),which(sumCoefInAllkos < -30) ) ]
#dim(ko_cmpd_matrix.filteredOutCurrencyMetab)
#summary(ko_cmpd_matrix.filteredOutCurrencyMetab)[1:6,1:5]
#  C00012              C00016               C00018               C00028               C00030          
#Min.   :0.0000000   Min.   :-2.0000000   Min.   :-1.0000000   Min.   :-4.0000000   Min.   :-1.000e+01  
#1st Qu.:0.0000000   1st Qu.: 0.0000000   1st Qu.: 0.0000000   1st Qu.: 0.0000000   1st Qu.: 0.000e+00  
#Median :0.0000000   Median : 0.0000000   Median : 0.0000000   Median : 0.0000000   Median : 0.000e+00  
#Mean   :0.0008705   Mean   : 0.0008704   Mean   : 0.0004352   Mean   :-0.0008704   Mean   : 7.254e-04  
#3rd Qu.:0.0000000   3rd Qu.: 0.0000000   3rd Qu.: 0.0000000   3rd Qu.: 0.0000000   3rd Qu.: 0.000e+00  
#Max.   :3.0000000   Max.   : 4.0000000   Max.   : 2.0000000   Max.   :10.0000000   Max.   : 4.000e+00 

#20-8-2025[1] 7934 7054
load("DataRR/CHEMnamsKEGGCMPDwithGlycansWithInv.rda")
CHEMnamsKEGGCMPD[colnames(ko_cmpd_matrix)[which(sumCoefInAllkos > 44)]]
############################### inspect kosbyspe #################################################
dim(kosbyspe)
#[1] 25816   331

kosbyspe[1:5,1:5]
#    1002367 1006003 1032069 1033732 1034346
#K00001       0       0       0       0       0
#K00002       0       0       0       0       0
#K00003       0       0       1       0       1
#K00004       0       0       0       0       0
#K00005       0       1       0       0       0



############################### work on making the two matrices conform #################################################
shared_kos <- intersect(rownames(kosbyspe), rownames(ko_cmpd_matrix))
length(shared_kos)
#17-9-25 [1] 7702  8-9-25 [1] 6662 [1] 7704
reduced_kosBYspe <- kosbyspe[shared_kos,]
dim(reduced_kosBYspe)
#17-9-25 [1] 7702 331  8-9-25 [1] 6662  331 [1] 7704  331
reduced_EMM.mat <- ko_cmpd_matrix[shared_kos,]
dim(reduced_EMM.mat)
#17-9-25 [1] 7702 7158   8-9-25 [1] 6662 6392 [1] 7704 7136

reduced_EMM.mat[1:5,1:5]
t(reduced_EMM.mat)[1:5,1:5]
#        K00001 K00002 K00003 K00004 K00005
#C00001     -1      0      0      0      0
#C00002      0      0      0      0      0
#C00003    -18      0     -1     -2     -3
#C00004     18      0      1      2      3
#C00005      1      7      1      0      0

###########################################################################################################################
####################################### 0 1 transformation of kosBYspe ####################################################
###########################################################################################################################
head(reduced_kosBYspe)
max(reduced_kosBYspe)
# 940
normalized=(reduced_kosBYspe >=1)+0
head(normalized)
#      556264 562982 596315 706433
#K00001      0      0      0      0
#K00002      0      0      0      0
#K00003      0      0      1      1
length(which(is.na(t(reduced_EMM.mat))) ) 
# 2062
idxs=is.na(t(reduced_EMM.mat))
arrayInd(idxs, dim(t(reduced_EMM.mat)))
t(reduced_EMM.mat)[7158,7702]
length(which(!is.na(t(reduced_EMM.mat))) )
# [1] 55128854
t.EMM<-t(reduced_EMM.mat)

low_currency_metabolites=c("C00001" ,"C00002" ,"C00008" ,"C00080" ,"C00009" ,"C00007" ,"C00013" ,"C00003" ,"C00004" ,"C00005" ,"C00006" ,"C00011" ,"C00010" ,"C00017" ,"C00562" ,"C00020" ,"C03024" ,"C03161" ,"C00585" ,"C01167" ,"C00615" ,"C00028" ,"C00030" ,"C00015" ,"C00044" ,"C00282" ,"C00035")

toBeRemoved<-which(rownames(t.EMM) %in% low_currency_metabolites)
t.EMM.filtered<-t.EMM[-toBeRemoved,]
dim(t.EMM.filtered)

idxs=which(is.na(t.EMM.filtered),arr.ind = T)

t.EMM.filtered[unique(idxs[,1]),unique(idxs[,2])]
View(t.EMM.filtered[unique(idxs[,1]),unique(idxs[,2])])

find_value(t.EMM.filtered, search_na = TRUE)
# some examples
#326 C00019 K20798    NA
#327 C00021 K20798    NA
#328 C00031 K20836    NA
#329 C06372 K20883    NA
#330 C20613 K20883    NA
#331 C02411 K20903    NA
#332 C02411 K20904    NA
#333 C00061 K20938    NA

na_positions <-find_value(t.EMM.filtered, search_na = TRUE)

length(which(is.na(t.EMM.filtered) ))
# 426
t.EMM.filtered[is.na(t.EMM.filtered)] <- 1

dim(t.EMM.filtered)
###########################################################################################################################
####################################### Get the S matrix by matrix mult ####################################################
###########################################################################################################################
#S.matrix <- as.matrix(reduced_EMM.mat) %*% as.matrix(reduced_kosBYspe)
S.matrix <- as.matrix(t.EMM.filtered)  %*%  as.matrix(normalized)# reduced_kosBYspe
dim(S.matrix)
#17-9-25 [1] 7158  331 ; 8-9-25[1] 6392  331

S.matrix[1:5,1:5]

save(S.matrix,file="./DataRR/new_Smatrix17Sept2025AllMetabolitesNoFilter.rda")

length(which(rowSums(S.matrix) != 0))
length(which(colSums(S.matrix) != 0))
Smatrix.cleaned <- S.matrix[rowSums(S.matrix) != 0, colSums(S.matrix) != 0]

# this has been done at the level of EMM matrix
#Smatrix.cleaned.lowCurrmetabFilteredOut<-Smatrix.cleaned[-toBeRemoved,]
#dim(Smatrix.cleaned.lowCurrmetabFilteredOut)



cat("dim cleaned Smat", dim(Smatrix.cleaned), "\n")
#17-9-25 dim cleaned Smat 4195 327 ;  8-9-25 dim cleaned Smat 3497 327 dim S matrix cleaned 2757 327
save(Smatrix.cleaned,file="./DataRR/new_Smatrix17Sept2025_4195_327.rda")
Smatrix.cleaned[1:5,1:5]
max(Smatrix.cleaned)#17-9-25 107;8-9-25 272
min(Smatrix.cleaned)#17-9-25 -86; 8-9-25 -512


###########################################################################################################################
####################################### Get the S matrix by matrix mult with EMM without currency metabolites ####################################################
###########################################################################################################################

# the followng step has been done at the level of EMM matrix....moreover NA values in EMM matrix have been replaced with 1 because
# involving transfer of electrons reactions or transfer of metil groups in tRNA 

#low_currency_metabolites=c("C00001" ,"C00002" ,"C00008" ,"C00080" ,"C00009" ,"C00007" ,"C00013" ,"C00003" ,"C00004" ,"C00005" ,"C00006" ,"C00011" ,"C00010" ,"C00017" ,"C00562" ,"C00020" ,"C03024" ,"C03161" ,"C00585" ,"C01167" ,"C00615" ,"C00028" ,"C00030" ,"C00015" ,"C00044" ,"C00282" ,"C00035")
#CHEMnamsKEGGCMPD[low_currency_metabolites]
#length(low_currency_metabolites)
#save(low_currency_metabolites,file="./DataRR/low_currency_metabolites.rda")


#toBeRemoved<-which(rownames(Smatrix.cleaned) %in% low_currency_metabolites)
#Smatrix.cleaned.lowCurrmetabFilteredOut<-Smatrix.cleaned[-toBeRemoved,]
#dim(Smatrix.cleaned.lowCurrmetabFilteredOut)
#8-9-25 [1] 3470  327

###########################################################################################################################
####################################### Get the S matrix by without species duplication ####################################################
###########################################################################################################################

# let's check if the final Smatrix does include the extras we want in the reverse B experiment (final extras selection has been discussed and decided 20-6-25)
load("DataRR/probiotics.10.rda")
load("DataRR/segata2019_16fusobact_total23.rda")
load("DataRR/tanoue15immuneboosterbacteria.rda")
length(intersect(probiotics,colnames(Smatrix.cleaned)))
#[1] 10
length(intersect(tanoue15immuneboosterbacteria,colnames(Smatrix.cleaned)))
#[1] 8
length(setdiff(tanoue15immuneboosterbacteria,colnames(Smatrix.cleaned)))
#[1] 7
length(setdiff(extras_exp1_b_reverse,colnames(Smatrix.cleaned)))
#[1] 0
length(intersect(extras_exp1_b_reverse,colnames(Smatrix.cleaned)))
#[1] 23

which(duplicated(colnames(Smatrix.cleaned)))
# [1] 306 309 316 321 322 325 326

colnames(Smatrix.cleaned)[which(duplicated(colnames(Smatrix.cleaned)))]
#[1] "1123263" "411465"  "469606"  "469618"  "469621"  "562982"  "596315" 
load("DataRR/newNAMSnewNAMSinv.rda")
newNAMS[colnames(Smatrix.cleaned)[which(duplicated(colnames(Smatrix.cleaned)))]]

which(colnames(Smatrix.cleaned) %in% colnames(Smatrix.cleaned)[which(duplicated(colnames(Smatrix.cleaned)))] )
#  [1]  26  92 135 139 140 186 200 306 309 316 321 322 325 326
# I will delete the first seven because older in computations compare to the species in col 306 309 316 321 322 325 326 
del<-which(colnames(Smatrix.cleaned) %in% colnames(Smatrix.cleaned)[which(duplicated(colnames(Smatrix.cleaned)))] )[1:7]
SMAT2025nodupl<-Smatrix.cleaned[,-del]
dim(SMAT2025nodupl)
#17-9-25 8-9-25 3470 320 #2757  320
dim(Smatrix.cleaned)
#8-9-25 [1] 4195  320; 3470 327 [1] 2757  327
save(SMAT2025nodupl,file="./DataRR/newSmatrix17Sept2025nodupl.rda")
######################################### function to find particular value sin the matrix under study ###########

find_value <- function(mat, value = NULL, tol = 1e-8, search_na = FALSE) {
  if (search_na) {
    idx <- which(is.na(mat), arr.ind = TRUE)
  } else {
    idx <- which(abs(mat - value) < tol, arr.ind = TRUE)
  }
  
  if (nrow(idx) == 0) {
    message("No matches found.")
    return(NULL)
  }
  
  results <- data.frame(
    row = rownames(mat)[idx[, 1]],
    col = colnames(mat)[idx[, 2]],
    value = mat[idx]
  )
  return(results)
}
#################################### old stuff ##########################################################################

# let's have a look at col 1
x<-ko_cmpd_matrix[,1]
negsums<-sum(x[x < 0])
possums<-sum(x[x > 0])

negkos <- which(ko_cmpd_matrix[,1 ] < 0)
poskos <- which(ko_cmpd_matrix[,1 ] > 0)

x[negkos] <- x[negkos]/ abs(negsums)
x[poskos] <- x[poskos]/ possums

summary(x)
#  Min.   1st Qu.    Median      Mean   3rd Qu.      Max. 
#-0.018198  0.000000  0.000000  0.000000  0.000000  0.009169 
summary(ko_cmpd_matrix[,1])
#  Min.  1st Qu.   Median     Mean  3rd Qu.     Max. 
#-40.0000   0.0000   0.0000  -0.0571   0.0000  16.0000 

