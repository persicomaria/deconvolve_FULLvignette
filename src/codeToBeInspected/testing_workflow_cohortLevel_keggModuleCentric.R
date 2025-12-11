setwd("~/deconvolve_github_persicomaria/FULL/codechuncks/")
source("src/processResults/processResults.R")

#save(procres_dcvt,file="./DataRR/procres_dcvt.rda")

load("DataRR/procres_dcvt.rda")
load("./Data/Smat_reverseB.rda")
Smat<-S_reverseB
dim(Smat)
Smat<-Smat[,-which(duplicated(colnames(Smat)))]
dim(Smat)
source("./src/find_patternsInKEGGmodules.v8.R")
DF2latexOrCSV<-list()
#names(procres_dcvt)
DF2latexOrCSV<-find_MetaboBactIndi_patterns(procres_dcvt,1:32)
names(DF2latexOrCSV)

#Remove entries where value is empty
#Adding UpOrDownInfo as component of hash values
#updating hNegmoreNeg
#before
#17908 
#after
#17473 
#updating hNeglessNeg
#15373 
#after
#14822 
#updating h0Neg
#10203 
#after
#9464 
#updating hNeg0
#17219 
#after
#16751 
#updating hPosNeg
#993 
#after
#0 
#updating hPos0
#17679 
#after
#17229 
#updating h0Pos
#before is 10141 
#after
#9393 
#updating hNegPos
#993 
#0 
#updating hPoslessPos
#15776 
#15240 
#updating hPosmorePos
#18618 
#18204 
#updating hUnknown
#993 
#0 
#updating hNoChange
#31776 
#updating hAll
#31776 