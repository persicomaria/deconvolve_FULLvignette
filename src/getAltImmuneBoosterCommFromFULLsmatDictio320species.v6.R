library(CVXR)
library(nnls)
library(SimDesign)

rm(list = ls())
setwd("~/deconvolve_github_persicomaria/QS/codechuncks/")

#save(SmatTgtQSexp,SmatSouQSexp,file="~/Deconvolve/Data/S.mat.keep.ntarget.nsou.QS.rda")
load("./Data/S.mat.keep.ntarget.nsou.QS.rda")
#Smat <- SmatSouQSexp
load("./Data/newNAMSnewNAMSinv.rda")

REF_COMMUNITY=colnames(SmatTgtQSexp)

#formatting our wref as matrix is required for matrix vector multiplication
simulated.composition.vec=as.matrix( rep(100/15, length(REF_COMMUNITY) ))
sum( simulated.composition.vec )
# 100

library(readxl)

target_df <- read_xlsx(path = "./Data/newtargetCommunity.xlsx")
target_simple.df<-as.data.frame(target_df)
dim(target_simple.df)
# 15 2
rownames(target_simple.df)<-target_simple.df[,2]
knitr::kable(head(target_simple.df, 20))


wref <-simulated.composition.vec
names(wref) <- rownames(target_simple.df)

load("./Data/Smat_reverseD.rda")
#load("./Data/Smat_reverseB.rda")
load("./Data/Smat23.rda")
length(intersect(colnames(Smat23),colnames(S_reverseD)))
#23

Smat<-S_reverseD
dim(Smat)
Smat<-Smat[,-which(duplicated(colnames(Smat)))]
dim(Smat)
#[1] 3578  327
commonSpeciesR<-intersect(colnames(Smat), names(wref))
length(commonSpeciesR)
# 15
dref = as.matrix(Smat[,commonSpeciesR]) %*% as.matrix(wref[commonSpeciesR])

names(dref)<-rownames(Smat)
head(dref)

"%w/o%" <- function(x, y) x[!x %in% y] #--  x without y
wstart <- colnames(Smat) %w/o% commonSpeciesR #names(wref)
length(wstart)
wStart<-rep(0,len=length(wstart))
names(wStart)<-wstart

source("./src/deconvoluteMAIN.v7.R")

source("./src/processResults.v3.R")

library(PCAtools)

#@ should I initialize two diff list one for noOMP and the other for yesOMP ?
#@ ? code for inspect the differences bw noOMP and yesOMP ?

deconvoluteMAINResultScenario_IMMUNEBOOSTER_startCommAllSmatDictio<-list()

deconvoluteMAINResultScenario_IMMUNEBOOSTER_startCommAllSmatDictio[["fullDictioOMPyes"]]<-list()

deconvoluteMAINResultScenario_IMMUNEBOOSTER_startCommAllSmatDictio[["fullDictioOMPyes"]]<-deconvoluteMAIN(Smat,
                                                                                                    dref,
                                                                                                    wref,
                                                                                                    wStart,
                                                                                                    xtrs=NULL,
                                                                                                    ompCall=TRUE)

str(deconvoluteMAINResultScenario_IMMUNEBOOSTER_startCommAllSmatDictio[["fullDictioOMPyes"]])
length(which(deconvoluteMAINResultScenario_IMMUNEBOOSTER_startCommAllSmatDictio[["fullDictioOMPyes"]]$wHat != 0))
#63

deconvoluteResOMPyes<-deconvoluteMAINResultScenario_IMMUNEBOOSTER_startCommAllSmatDictio[["fullDictioOMPyes"]]
head(sort(deconvoluteResOMPyes$wHat,decreasing = T))
#435590  1235789   626939   469591   537006   665956 
#9.721743 7.551529 7.170434 5.888247 5.468170 5.243775 

proc_deconvolute_IMMUNEBOOSTER_startCommAllSmatDictioOMPyes<-processResults(deconvoluteResOMPyes, Smat, NULL, NULL,"no",2.5)

str(proc_deconvolute_IMMUNEBOOSTER_startCommAllSmatDictioOMPyes)
#@
length(grep("ref_" ,proc_deconvolute_IMMUNEBOOSTER_startCommAllSmatDictioOMPyes$groups))
#[1] 15
length(grep("hat_" ,proc_deconvolute_IMMUNEBOOSTER_startCommAllSmatDictioOMPyes$groups))
#@ [1] 312 but this should be 63 !
length(grep("start_" ,proc_deconvolute_IMMUNEBOOSTER_startCommAllSmatDictioOMPyes$groups))
#@ [1] 312 but this should be 327
length(proc_deconvolute_IMMUNEBOOSTER_startCommAllSmatDictioOMPyes$finalSelection)
#26


deconvoluteMAINResultScenario_IMMUNEBOOSTER_startCommAllSmatDictio[["fullDictioOMPno"]]<-list()
deconvoluteMAINResultScenario_IMMUNEBOOSTER_startCommAllSmatDictio[["fullDictioOMPno"]]<-deconvoluteMAIN(Smat,
                                                                                                    dref,
                                                                                                    wref,
                                                                                                    wStart,
                                                                                                    xtrs=NULL,
                                                                                                    ompCall=FALSE)
str(deconvoluteMAINResultScenario_IMMUNEBOOSTER_startCommAllSmatDictio)
head(sort(deconvoluteMAINResultScenario_IMMUNEBOOSTER_startCommAllSmatDictio[["fullDictioOMPno"]]$wHat,decreasing = T))
deconvoluteResOMPno<-deconvoluteMAINResultScenario_IMMUNEBOOSTER_startCommAllSmatDictio[["fullDictioOMPno"]]
#435590  1235789   626939   469591   537006   665956 
#9.700922 7.550579 7.152276 5.874396 5.467469 5.221459 
length(which(deconvoluteResOMPno$wHat != 0))
# 65 , two more respect the OMP yes

bact.OMPno<-names(deconvoluteResOMPno$wHat[which(deconvoluteResOMPno$wHat != 0)])
bact.OMPno
bact.OMPyes<-names(deconvoluteResOMPno$wHat[which(deconvoluteResOMPyes$wHat != 0)])
setdiff(bact.OMPno,bact.OMPyes)
#[1] "471189" "742741"
newNAMS[setdiff(bact.OMPno,bact.OMPyes)]
#471189                    742741 
#"Gordonibacter_pamelaeae"   "Clostridium_symbiosum" 

proc_deconvolute_IMMUNEBOOSTER_startCommAllSmatDictioOMPno<-processResults(deconvoluteResOMPno, Smat, NULL, NULL,"no",2.5)
str(proc_deconvolute_IMMUNEBOOSTER_startCommAllSmatDictioOMPno)
names(proc_deconvolute_IMMUNEBOOSTER_startCommAllSmatDictioOMPno)
#[1] "wSmat"                 "groups"                "finalSelection"        "pcatoolsRes"           "final_variables_cmpds"

length(grep("ref_" ,proc_deconvolute_IMMUNEBOOSTER_startCommAllSmatDictioOMPno$groups))
#[1] 15
 length(grep("hat_" ,proc_deconvolute_IMMUNEBOOSTER_startCommAllSmatDictioOMPno$groups))
#[1] 312
 length(grep("start_" ,proc_deconvolute_IMMUNEBOOSTER_startCommAllSmatDictioOMPno$groups))
#[1] 312
 length(proc_deconvolute_IMMUNEBOOSTER_startCommAllSmatDictioOMPno$finalSelection)
#[1] 26
save(proc_deconvolute_IMMUNEBOOSTER_startCommAllSmatDictioOMPno,
     proc_deconvolute_IMMUNEBOOSTER_startCommAllSmatDictioOMPyes,
     deconvoluteResOMPno,
     deconvoluteResOMPyes,
     file="deconvoluteRes_ProcRes_IMMUNEBOOSTER_startCommAllSmatDictio.rda")
 
 

#################### let's have a look at the algorithm's choices ###############################################################################
dim(Smat)
perbacteria.mat=t(as.matrix(Smat)) # 

clust.perbacteria<-hclust(dist(perbacteria.mat))

#clust.perbacteria$labels[clust.perbacteria$order]

M = cor(Smat) # all paiwise correlation values

#LabelCol<-as.vector(rownames(M))
#head(LabelCol )

library(corrplot)
corrplot(M[clust.perbacteria$labels[clust.perbacteria$order],
              clust.perbacteria$labels[clust.perbacteria$order]] ,
            type = 'lower', 
            #tl.col=LabelCol, 
            tl.cex=0.3,
            cl.ratio = 0.2,
            tl.srt = 45,
            col = c( "blue","turquoise","pink","gold","orange", "brown"))

idx=which(deconvoluteResOMPno$wHat != 0)


fn=paste(k,".CorrplotOrdered.pdf",sep="")
pdf(file=fn,width=6,height=6)
corrplot(M[names(deconvoluteResOMPno$wHat)[idx],
           names(deconvoluteResOMPno$wRef) ],
         type = 'lower',
         #tl.col=LabelCol, 
         tl.cex=0.3, 
         cl.ratio = 0.2, 
         tl.srt = 45,
         col = c( "blue","turquoise","pink","gold","orange", "brown"))


dev.off()
LabelCol=""







