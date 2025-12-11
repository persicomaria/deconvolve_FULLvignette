setwd("~/deconvolve_github_persicomaria/FULL/codechuncks/")
#source("src/processResults/processResults.R")

#save(procres_dcvt,file="./DataRR/procres_dcvt.rda")

load("DataRR/procres_dcvt.rda")
names(procres_dcvt)
load("DataRR/listOfRes_listOfHashes_list2xtable.rda")
library(hash)

keys(listOfRes$listOfH$hPosmorePos)
values(listOfRes$listOfH$hNegmoreNeg)
View(listOfRes$list2xtable$hPoslessPos)
values(listOfRes$listOfH$hAll)

dim(procres_dcvt$hea16$wSmatDiffCateg)

dim(procres_dcvt$hea15$wSmatDiffCateg)

load("./DataRR/keggModuleData.rda")

#load("./Data/Smat_reverseB.rda")
#Smat<-S_reverseB
#dim(Smat)
#Smat<-Smat[,-which(duplicated(colnames(Smat)))]
#dim(Smat)

source("./src/find_patternsInKEGGmodules.v15.R")
DF2latexOrCSVlongFwideF1wF2<-list()
#names(procres_dcvt)
DF2latexOrCSVlongFwideF1wF2<-find_MetaboBactIndi_patterns(procres_dcvt,1:32,keggModuleDataListOf3Slots)
names(DF2latexOrCSVlongFwideF1wF2)
save(DF2latexOrCSVlongFwideF1wF2,file="DataRR/DF2latexOrCSVlongFwideF1wF2.rda")
dim(DF2latexOrCSVlongFwideF1wF2[["WF2"]]$hPos0)
dim(DF2latexOrCSVlongFwideF1wF2[["WF2"]]$h0Pos)
dim(DF2latexOrCSVlongFwideF1wF2[["WF2"]]$hPoslessPos)

head(DF2latexOrCSVlongFwideF1wF2[["WF2"]]$h0Pos)

##########################################################################################################################
View(DF2latexOrCSV$hNegmoreNeg)
View(DF2latexOrCSV$hNeglessNeg)
View(DF2latexOrCSV$h0Neg)

DF2latexOrCSV$h0Neg
#   keggModulesIDs collapsed_metabolites transCat bacteria relAbuBactUpOrDown result_indiCollapsedBy_metabolite_groups....Individuals..
#1         M00535         C00022;C06032    h0Neg   469599                  1                                               hea11;hea30
#2         M00118                C00051    h0Neg   469599                  1                                               hea11;hea30
#3         M00169                C00022    h0Neg   469599                  1                                               hea11;hea30
#4         M00017         C00263;C02291    h0Neg   469599                  1                                               hea11;hea30
#5         M00021                C00283    h0Neg   469599                  1                                               hea11;hea30


View(DF2latexOrCSV$h0Pos)


#   keggModulesIDs collapsed_metabolites transCat bacteria relAbuBactUpOrDown result_indiCollapsedBy_metabolite_groups....Individuals..
#1         M00741                C00100    h0Pos   469603                  1                                                     hea30
#2         M00013                C00100    h0Pos   469603                  1                                                     hea30
#3         M00774                C00100    h0Pos   469603                  1                                                     hea30
#4         M00125                C04454    h0Pos   469603                  1                                                     hea30
#5         M00375                C00100    h0Pos   469603                  1                                                     hea30
###################################################################################################################################
# observations and problems

DF2latexOrCSV$hAll
View(DF2latexOrCSV$hAll)
DF2latexOrCSV$hAll[,"collapsed_metabolites" ]
DF2latexOrCSV$h0Pos[,"collapsed_metabolites" ]

unique(DF2latexOrCSV$h0Pos[,"keggModulesIDs" ])
unique(DF2latexOrCSV$hAll[,"keggModulesIDs" ])

load("./DataRR/listOfRes_listOfHashes_list2xtable.rda")
tCat="hAll"
colnames(listOfRes[["list2xtable"]][[tCat]])# [ reached 'max' / getOption("max.print") -- omitted 31443 rows ]
#329     C00016 537937_-1      hea17
#330     C00016 511145_-1      hea18
#331     C00016 716541_-1      hea19
#332     C00016 511145_-1       hea2
#333     C00016  457424_1      hea20

listOfRes[["listOfH"]][[tCat]] #Reached getOption(max.print)=1000 -- omitted 30776 entries.
# internally to generate_hash
mat.all<-which(procres_catMatrix != 0, arr.ind = TRUE)
identical(colnames(procres_catMatrix),colnames(procres_catMatrix)[mat.all[rownames(mat.all)%in%key,"col"]])
unique(listOfRes[["list2xtable"]][[tCat]][,"Bacterium"])
# found that listOhH for hAll initialization was absent

df.tmp <- hash_to_latex_table(listOfRes[["listOfH"]][[tCat]], return_xtable = FALSE)
dim(df.tmp)#[1] 31776     3

tail(df.tmp)

unique(df.tmp[,"Bacterium"])

####################################################################################################################
procres_dcvt$hea11$wSmatDiffCateg[c("C00022","C06032","C00051","C00263","C02291","C00283"),"469599"]
procres_dcvt$hea30$wSmatDiffCateg[c("C00022","C06032","C00051","C00263","C02291","C00283"),"469599"]
####################################################################################################################

unique(DF2latexOrCSV$h0Neg$keggModulesIDs)
load("./Data/Module_Dictionary_keggID_Description_ModuleNames.rda")
myModIDs=unique(DF2latexOrCSV$h0Neg$keggModulesIDs)
Module_Names.df[,]
Module_Names.df[which(Module_Names.df$keggModulID %in% myModIDs),]

procres_dcvt$hea11$wSmatDiffCateg[c("C00022","C06032"),]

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

load("./DataRR/DF2latexOrCSVlongFwideF1wF2.rda")
View(DF2latexOrCSVlongFwideF1wF2$WF2$h0Pos)
