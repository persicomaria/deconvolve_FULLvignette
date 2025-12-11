source("./src/find_patternsInKEGGmodules.v14.R")

source("src/processResults/processResults.R")
load("./DataRR/keggModuleData.rda")
load("DataRR/procres_dcvt.rda")

find_MetaboBactIndi_patterns(procres_dcvt,1:32,keggModuleDataListOf3Slots)


DF2latexOrCSVlongFwideF1wF2<-find_MetaboBactIndi_patterns(procres_dcvt,1:32,keggModuleDataListOf3Slots)
names(DF2latexOrCSV)