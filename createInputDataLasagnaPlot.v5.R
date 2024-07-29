### checks 
### improvements 
rm(list=ls())
ls()
setwd("~/deconvolve_github_persicomaria/FULL/codechuncks/")
getwd()

load("./Data/allcmpdfFromPCsLdgs_exp1b.rda")
load("./Data/Smat2deconvolve.311col.Exp1b.rda")
load("./Data/reordered.listOfDataFramesBoth.rda")
load("Data/prototype_scenario1_2.rda")
load("./Data/Smat17.extras.exp1b.rda")
load("./Data/deconvolveResultScenario1b.rda")
#load("./Data/toplotByHindScenario1b_rev.rda")
#load("./Data/EXTRAS.list.rda")

ls()

extras_exp1b<-colnames(Smat17)
EXTRAS.list<-list()
inputdataLasagnaDisj=list()
inputdataLasagnaOvl=list()
setA_setB_setC_setdiffEXTRAS=list()

for(i in 1:22){
  
  patString=paste('pat',i,sep="") 
  setA_setB_setC_setdiffEXTRAS[[patString]]=list()
  EXTRAS.list[[patString]]<-list()
  #################################################################
  
  keepRef=which(rownames(reordered.listOfDataFramesH[[prototype_scenario1_2[i]]]) %in% colnames(Smat2deconvolve))
  
  myWrefReordered=which(reordered.listOfDataFramesH[[prototype_scenario1_2[i]]]$ V2[keepRef] !=0)
  
  speciesInHProto=rownames(reordered.listOfDataFramesH[[prototype_scenario1_2[i]]])[keepRef][myWrefReordered]
  
  #################################################################
  
  keep=which(rownames(reordered.listOfDataFramesCRC[[i]]) %in% colnames(Smat2deconvolve))
  
  myWstartReordered=which(reordered.listOfDataFramesCRC[[i]]$ V2[keep] !=0)
  
  speciesInpat=rownames(reordered.listOfDataFramesCRC[[i]])[keep][myWstartReordered]
  
  wstart1b<-reordered.listOfDataFramesCRC[[i]]$ V2[keep][myWstartReordered] 
  names(wstart1b)<-speciesInpat
  
  SmatpatSpecies=Smat2deconvolve[,names(wstart1b)]
  
  #EXTRAS=setdiff(extras_exp1b,names(wstart1b))
  
  setA=setdiff(speciesInHProto,speciesInpat)
  setA_setB_setC_setdiffEXTRAS[[patString]][["setA"]]<-setA
  
  setB=setdiff(speciesInpat,speciesInHProto)# peculiar pat indi
  setA_setB_setC_setdiffEXTRAS[[patString]][["setB"]]<-setB
  
  setC=intersect(speciesInHProto,speciesInpat)
  setA_setB_setC_setdiffEXTRAS[[patString]][["setC"]]<-setC
  
  EXTRAS.list[[patString]]<-setdiff(extras_exp1b,speciesInpat)
  
  setA_setB_setC_setdiffEXTRAS[[patString]][["EXTRAS"]]<- EXTRAS.list[[patString]] #setdiff(,speciesInpat)
  
  #<-> solutionSet INCLUDES THE SETDIFF, THE COMMON AND THE EXTRAS
  solutionSet=names(deconvolveResultScenario1b[[patString]][["wHat1b"]])
  
  inputSW.pat=t(t(Smat2deconvolve[,solutionSet]) * as.vector(deconvolveResultScenario1b[[patString]][["wHat1b"]][,1]))
  dim(inputSW.pat)
  
  inputSW.1.pat<-inputSW.pat[,unique(c(setB,EXTRAS.list[[patString]]))] # set B is inside pat individual setA is inside reference (diseased individual)
  dim(inputSW.1.pat) # INPUT FOR DRAWING THE DISJOINT SET LASAGNA PLOT (setB plus set C plus extras)
  
  inputSW.2.pat=inputSW.pat[,setC]
  dim(inputSW.2.pat)
  
  #<-> REFERENCE Set IN REVERSE EXPERIMENT (ALIAS BACTERIA IN PATIENT) INCLUDES THE SETDIFF AND THE "IN COMMON WITH ASSOCIATED patLTHY " 
  refSet=names(deconvolveResultScenario1b[[patString]][["wref"]])
  
  inputSW.ref=t(t(Smat2deconvolve[,refSet]) * as.vector(deconvolveResultScenario1b[[patString]][["wref"]]))
  dim(inputSW.ref)
  
  inputSW.1.ref<-inputSW.ref[,setA]
  inputSW.2.ref<-inputSW.ref[,setC]
  colnames(inputSW.2.ref)<-paste0('ref_',colnames(inputSW.2.ref))
  #dim(inputSW.2.ref)
  #patd(colnames(inputSW.2.pat))
  
  inputdataLasagnaDisj[[patString]]<-cbind( inputSW.1.pat,inputSW.1.ref)
  inputdataLasagnaOvl[[patString]]<-cbind(inputSW.2.pat,inputSW.2.ref)
  
}

str(inputdataLasagnaOvl)
str(inputdataLasagnaDisj)
str(setA_setB_setC_setdiffEXTRAS)

save(inputdataLasagnaOvl,inputdataLasagnaDisj,setA_setB_setC_setdiffEXTRAS,file="Data/inputData2LASAGNAplotAllCompounds.rda")

dim(inputdataLasagnaDisj[[patString]])
#[1] 3578   91
#> 40+34+17
#[1] 91

dim(inputdataLasagnaOvl[[patString]])
# 40 + 40 , two times the overlap set

#compoundsFromModules.list.rda

load("Data/compoundsFromModules.list.rda")
length(compoundsFromModules.list) # 482 MODULES IN KEGG, https://www.genome.jp/kegg/docs/module_statistics.html

################################################# GENERATING FILTERED AD HOC COMPOUNDS SET FOR VISUALIZATION BY LASAGNA PLOT ####

##########@@@@@@@@@@@@@@@@@@@##########################@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@#######################@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@

cmpLdgsOverlapWithcmpsInKeggModule=list()

for(i in 1:22){ # 
  
  patString=paste('pat',i,sep="") 
  
  
  for(j in 1:length(compoundsFromModules.list)){
    cat(j,"\n")  
    keggModID<-names(compoundsFromModules.list)[j]
    
    incommoncpd.2=intersect(compoundsFromModules.list[[keggModID]], allcmpdfFromPCsLdgs[[patString]])
    cat("how many cmpds do module ", keggModID,"and cmpdsLoadings have in common?",length(incommoncpd.2),"\n")
    #
    idModuleString=paste(keggModID,'_',patString,sep="")
    
    cmpLdgsOverlapWithcmpsInKeggModule[[idModuleString]]=list()
    cmpLdgsOverlapWithcmpsInKeggModule[[idModuleString]]<-incommoncpd.2
  }
}

length(names(cmpLdgsOverlapWithcmpsInKeggModule))
#[1] 10604

which(unlist(lapply(cmpLdgsOverlapWithcmpsInKeggModule,function(x) length(x) >2 )))
#M00060_pat4  M00060_pat5 M00019_pat14 M00060_pat14 M00060_pat16 M00019_pat17 M00060_pat19 
#1504         1986         6285         6324         7288         7731         8734 

 cmpLdgsOverlapWithcmpsInKeggModule[["M00060_pat16"]]
#[1] "C06022" "C04652" "C04824" "C04932"
#M00060 KDO2-lipid A biosynthesis, Raetz pathway, LpxL-LpxM type
# M00064 ADP-L-glycero-D-manno-heptose biosynthesis

#M00019 Valine/isoleucine biosynthesis, pyruvate => valine / 2-oxobutanoate => isoleucine

length(which(unlist(lapply(cmpLdgsOverlapWithcmpsInKeggModule,function(x) length(x) >1 ))))
## 110

which(unlist(lapply(cmpLdgsOverlapWithcmpsInKeggModule,function(x) length(x) ==0 )))
#M00002_pat1 M00005_pat1 M00006_pat1 M00008_pat1 M00009_pat1 M00010_pat1 M00011_pat1 M00012_pat1 M00013_pat1 M00014_pat1 M00015_pat1 
#2           5           6 
#####################################################################################################################################################
################ MAIN PURPOSE OF THIS PART OF THE CODE IS TO BUILD COMPOUNDS SETS list; a element of this list (patient related)  is
#ONE OF THE PARAMETERs FOR FUNCTION GENERATING THE LASAGNA PLOT
# WE WANT THAT EACH COMPOUND SET IS THE UNION OF COMPOUNDS DERIVED FROM LOADINGS ANALYSES AND COMPOUNDS ASSOCIATED WITH TOP n MODULE 
# TOP N AFTER SORTING THE RESULTS OF NORM(WSmat,"F" )
#####################################################################################################################################################

############################################# L2 NORM OF A MATRIX AS A WAY TO MEASURE THE MAGNITUDE OF ITS ELEMENT ##############
############################################## INTERPRETED HERE AS A MEASURE OF THE INFORMATION CONTENT OF THE MATRIX ###########
############################################# also CONNECTING DECONVOLVE ANALYSIS WITH KEGG MODULES AND PATHWAYS ################

######################## LASAGNA WITH DISJOINT SET ##############################################################################

N=2
l2NormMat=list()
#l2Norm.vec=c()
compoundsSubset=list()
compounds2LASAGNAdsj=list()
finalCmpdsSet=list()
topNmodule=list()
#cmpLdgsOverlapWithcmpsInKeggModule=list()
df.zeroOne.Disj.list=list()

moduleHits.tmp=names(which(unlist(lapply(cmpLdgsOverlapWithcmpsInKeggModule,function(x) length(x) >0 ))))
moduleHits=unique(unlist(lapply(moduleHits.tmp, function(x) strsplit(x, split = "_",fixed=T)[[1]][1])))
moduleHits # 125 kegg modules having overlap == at least 1 with componds set derived from oadings analysis

for(i in 1:22){ # length(inputdataLasagnaDisj)
  
  patString=paste('pat',i,sep="") 
  
  finalCmpdsSet[[patString]]=list()
  #
  compounds2LASAGNAdsj[[patString]]=list()
  topNmodule[[patString]]=list()
  
  # 
  tmp.df=inputdataLasagnaDisj[[patString]]
  #dim(tmp.df)
  #measuring the "information content" inside the union of all WS matrices
  #
  for(j in 1:length(moduleHits)){
    
    keggModID<-moduleHits[j]
    #names(compoundsFromModules.list)[1]
    
    incommoncpd=intersect(compoundsFromModules.list[[keggModID]], rownames(tmp.df))
    #cat("how many cmpds do module hit ", keggModID,"and lasagna have in common?",length(incommoncpd),"\n")
    #show(incommoncpd)
    
    if(length(incommoncpd)>0){
      compoundsSubset[[patString]][[paste0(keggModID,'_cm')]]<-list()
      compoundsSubset[[patString]][[paste0(keggModID,'_cm')]]<-incommoncpd
      #incommoncpdIDs=rownames(tmp.df) %in% incommoncpd
      cat(dim(tmp.df[incommoncpd,]),"\n")
      
      
      l2NormMat[[patString]][[paste0(keggModID,'_cm')]]=list()
      
      l2NormMat[[patString]][[paste0(keggModID,'_cm')]]<-norm(as.matrix(tmp.df[incommoncpd,]),type="F")
      
    }
    #
    
  }
  keggModID.topN=names(sort(unlist(l2NormMat[[patString]]),decreasing=T) )[1:N]
  topNmodule[[patString]]<-keggModID.topN
  
  cat("here we have the topN for this indi:",keggModID.topN,"\n")
  
  temp.vec=c()
  for(m in 1:N)  {
    
    #tmp=paste0(patString,".",collapse="")
    #tmp2=sub(tmp,"",keggModID.topN[m])
    temp.vec=c(temp.vec,compoundsSubset[[patString]][[keggModID.topN[m]]])
    
  }
  finalCmpdsSet[[patString]]=unique(temp.vec)
  cat("len cmpds set in top N modules is ",length(finalCmpdsSet[[patString]]) ,"\n")
  
  cat("intersection is ",length(intersect(finalCmpdsSet[[patString]],allcmpdfFromPCsLdgs[[patString]])) ,"\n")
  compounds2LASAGNAdsj[[patString]]<-union(allcmpdfFromPCsLdgs[[patString]],finalCmpdsSet[[patString]])# compoundsSubset[[keggModID.topN]]  
 
   cat("end collecting union of cmpds for patient: " , patString,"\n")
   #cat("end collecting union of cmpds for patient: " , patString,"\n")
   
   df.zeroOne.Disj.list[[patString]]=list()
   for(m in 1:N)  {
     df.zeroOne.Disj.list[[patString]][[keggModID.topN[m]]]=list()
     
     df.zeroOne.Disj.list[[patString]][[keggModID.topN[m]]]<-ifelse(compounds2LASAGNAdsj[[patString]] %in% compoundsSubset[[patString]][[keggModID.topN[m]]],1,0)
   }
  
  cat("end generating zero ones mat with matching cmpds for patient: " , patString,"\n")
  cat("end for cycle for patient: " , patString,"\n")
}


#C00085 M00345 
str(df.zeroOne.Disj.list)
str(compounds2LASAGNAdsj)

fNameTopNcompounds=paste('compounds2LASAGNAdsj_top',N,'exp1b.rda',sep="")

save(compounds2LASAGNAdsj,file=paste("Data/",fNameTopNcompounds,sep=""))

save(compoundsSubset,file="Data/compoundsSubset.dsj.exp1b.rda")

save(topNmodule,file="Data/topNmodule.dsj.exp1b.rda")

save(df.zeroOne.Disj.list,file="Data/df.zeroOne.Disj.list.exp1b.rda")
#################################### LASAGNA DERIVED FROM OVERLAP SET OF BACTERIA (BOTH IN HEALTHY AND IN DISEASED people)

N=2
l2NormMat=list()
compoundsSubset=list()
compounds2LASAGNAovl=list()
finalCmpdsSet=list()
topNmoduleOVL=list()
df.zeroOne.Ovl.list=list()
#cmpLdgsOverlapWithcmpsInKeggModule=list()

#moduleHits.tmp=names(which(unlist(lapply(cmpLdgsOverlapWithcmpsInKeggModule,function(x) length(x) >0 ))))
#moduleHits=unique(unlist(lapply(moduleHits.tmp, function(x) strsplit(x, split = "_",fixed=T)[[1]][1])))

# we have already this:
#moduleHits

for(i in 1:22){ # length(inputdataLasagnaDisj)
  
  patString=paste('pat',i,sep="") 
  
  finalCmpdsSet[[patString]]=list()
  
  compounds2LASAGNAovl[[patString]]=list()
  topNmoduleOVL[[patString]]=list()
  
  # here I am including also part of the reference to be measured as information content of the pair patlthy diseased ....
  tmp.df=inputdataLasagnaOvl[[patString]][,setA_setB_setC_setdiffEXTRAS[[patString]][["setC"]]]
  dim(tmp.df)
  #measuring the "information content" inside the union of all WS matrices
  #l2NomrMat[[patString]]=list()
  for(j in 1:length(moduleHits)){
    
    keggModID<-moduleHits[j]
    #names(compoundsFromModules.list)[1]
    
    incommoncpd=intersect(compoundsFromModules.list[[keggModID]], rownames(tmp.df))
    #cat("how many cmpds do module hit ", keggModID,"and lasagna have in common?",length(incommoncpd),"\n")
    #show(incommoncpd)
    
    if(length(incommoncpd)>0){
      compoundsSubset[[patString]][[paste0(keggModID,'_cm')]]<-list()
      compoundsSubset[[patString]][[paste0(keggModID,'_cm')]]<-incommoncpd
      #incommoncpdIDs=rownames(tmp.df) %in% incommoncpd
      cat(dim(tmp.df[incommoncpd,]),"\n")
      
      
      l2NormMat[[patString]][[paste0(keggModID,'_cm')]]=list()
      
      l2NormMat[[patString]][[paste0(keggModID,'_cm')]]<-norm(as.matrix(tmp.df[incommoncpd,]),type="F")
      
    }
  }
  cat("end visiting all modules for patient: " , patString,"\n")
  
    keggModID.topN=names(sort(unlist(l2NormMat[[patString]]),decreasing=T) )[1:N]
    topNmoduleOVL[[patString]]<-keggModID.topN
    
    cat("here we have the topN for this indi:",keggModID.topN,"\n")
    
    temp.vec=c()
    for(m in 1:N)  {
      temp.vec=c(temp.vec,compoundsSubset[[patString]][[keggModID.topN[m]]])
      
    }
    finalCmpdsSet[[patString]]=unique(temp.vec)
    cat("len cmpds set in top N modules is ",length(finalCmpdsSet[[patString]]) ,"\n")
    
    cat("intersection is ",length(intersect(finalCmpdsSet[[patString]],allcmpdfFromPCsLdgs[[patString]])) ,"\n")
    compounds2LASAGNAovl[[patString]]<-union(allcmpdfFromPCsLdgs[[patString]],finalCmpdsSet[[patString]])# compoundsSubset[[keggModID.topN]]  
    
    cat("end collecting union of cmpds for patient: " , patString,"\n")
    df.zeroOne.Ovl.list[[patString]]=list()
    for(m in 1:N)  {
    df.zeroOne.Ovl.list[[patString]][[keggModID.topN[m]]]=list()
    
    df.zeroOne.Ovl.list[[patString]][[keggModID.topN[m]]]<-ifelse(compounds2LASAGNAovl[[patString]] %in% compoundsSubset[[patString]][[keggModID.topN[m]]],1,0)
    #rownames(df.zeroOne.Ovl.list[[patString]][[keggModID.topN[m]]])<-compounds2LASAGNAovl[[patString]]
    
    }
    
    cat("end generating zero ones mat with matching cmpds for patient: " , patString,"\n")
    
    }
  
str(df.zeroOne.Ovl.list)
#C00085 M00345 
str(compounds2LASAGNAovl)
fNameTopNcompounds=paste('compounds2LASAGNAovl_top',N,'exp1b.rda',sep="")
save(compounds2LASAGNAovl,file=paste("Data/",fNameTopNcompounds,sep=""))

save(compoundsSubset,file="Data/compoundsSubset.ovl.exp1b.rda")
save(df.zeroOne.Ovl.list,file="Data/df.zeroOne.Ovl.list.exp1b.rda")

top5=list()
top5<-lapply(l2NormMat,function(x) names(sort(unlist(x),decreasing=T))[c(1:5)] )
str(top5)
sorted=list()
sorted<-lapply(l2NormMat,function(x) sort(unlist(x),decreasing=T))
str(sorted)

##################################### prepare generation of zero one matrices mapping cmpds to modules #########################
#lasagna01Toplot=list()
df2hm.ovl<-list()#data.frame()
N=2

for(i in 1:22){
  
  patString=paste('pat',i,sep="") 
  df2hm.ovl[[patString]]=list()
  
  df2hm.ovl[[patString]]<-do.call(cbind,df.zeroOne.Ovl.list[[patString]] )
 
  rownames(df2hm.ovl[[patString]])<-compounds2LASAGNAovl[[patString]]
  
  #colnames(df.temp)<-keggModID.topN
  
  #df.zeroOne.Ovl.list[["pcaLdgs"]]<-ifelse(compounds2LASAGNAovl[[patString]] %in% allcmpdfFromPCsLdgs[[patString]],1,0)
  
  #lasagna01Toplot[[patString]]<-data.frame(df.temp, "Ldgs"=as.vector(df.zeroOne.Ovl.list[["pcaLdgs"]]),"chemNames"=as.vector(CHEMnamsKEGGCMPD[rownames(df.temp)]) )
  #View(df.temp)
  
}

head(df2hm.ovl[[patString]])

#View(lasagna01Toplot[[patString]]) 
save(df2hm.ovl,file="df2hm.ovl.rda")

##################################### prepare generation of zero one matrices mapping cmpds to modules to be put at bottom of lasagna disjoint #########################
#lasagna01Toplot=list()
df2hm.dsj<-list()#data.frame()
#N=2

for(i in 1:22){
  
  patString=paste('pat',i,sep="") 
  df2hm.dsj[[patString]]=list()
  
  df2hm.dsj[[patString]]<-do.call(cbind,df.zeroOne.Disj.list[[patString]] )
  #rownames(df2hm.ovl[[patString]])<-compounds2LASAGNAovl[[patString]]
  rownames(df2hm.dsj[[patString]])<-compounds2LASAGNAdsj[[patString]]
  
  #colnames(df.temp)<-keggModID.topN
  
  #df.zeroOne.dsj.list[["pcaLdgs"]]<-ifelse(compounds2LASAGNAdsj[[patString]] %in% allcmpdfFromPCsLdgs[[patString]],1,0)
  
  #lasagna01Toplot[[patString]]<-data.frame(df.temp, "Ldgs"=as.vector(df.zeroOne.dsj.list[["pcaLdgs"]]),"chemNames"=as.vector(CHEMnamsKEGGCMPD[rownames(df.temp)]) )
  #View(df.temp)
  
}

head(df2hm.dsj[[patString]])
str(df2hm.dsj)
#View(lasagna01Toplot[[patString]]) 
save(df2hm.dsj,file="df2hm.dsj.rda")

library(gplots)
library(ggplot2)
library(dendextend)

load("~/Deconvolve/Data/CHEMnamsKEGGCMPDwithGlycansWithInv.rda")

N=2
a= as.matrix(df2hm.dsj[[patString]])  #as.data.frame(lasagna01Toplot[[patString]])[,1:3]
rownames(a)<-as.vector(CHEMnamsKEGGCMPD[rownames(a)])
#colnames(a)<-c(keggModules[sub('_cm$',"",colnames(a)[1:N])],"FromLdgs")
View(a)
rownames(a)

library(pheatmap)
pdf("./pat22.AFFECTEDkeggModules.pdf", width=5,height=8)
# Draw pattmap
pheatmap(a, display_numbers = F, color = colorRampPalette(c('white','grey40'))(2), cluster_rows = F, cluster_cols = F, fontsize_number = 15)

#heatmap(a)# , cluster_rows = FALSE, cluster_cols = FALSE , color = c("white", "grey40")
dev.off()


############################################## ABEMUS FILTERED AD HOC COMPOUNDS SET ######################
####################################### LASAGNA PLOT healthy individual 32 ############################################
library(RColorBrewer)
library(viridisLite)
library(circlize)
library("dendextend")
#
#load("./Data/deconvolveResultScenario1b_rev.rda")
#load("./Data/toplotByHindScenario1b_rev.rda")

source("./src/generateLasagnaSSTorMST.v15.R") 

nClBact=4
nClCPDS=4

for(i in 1:22){
  
  #i=32
  #do you have all these?
  patString=paste('pat',i,sep="") 
  
  wHat=deconvolveResultScenario1b[[patString]]$wHat1b
  #length(wHat)
  wref=deconvolveResultScenario1b[[patString]]$wref
  #length(wref)
  dref=deconvolveResultScenario1b[[patString]]$dref[,1]
  #length(dref)  
  dhat=deconvolveResultScenario1b[[patString]]$dHat1b[,1]
  #length(dhat)
  
  hm<-generateLasagnaFromWSmat(#sSTnoOvl_nSTwithOvl='sSTnoOvl',
    patString,#'hea32',
    setA_setB_setC_setdiffEXTRAS[[patString]][["EXTRAS"]],
    inputdataLasagnaDisj[[patString]],
    inputdataLasagnaOvl[[patString]],
    setA_setB_setC_setdiffEXTRAS[[patString]][["setA"]],
    setA_setB_setC_setdiffEXTRAS[[patString]][["setB"]],
    setA_setB_setC_setdiffEXTRAS[[patString]][["setC"]],#NULL
    wHat,
    wref,
    dref,
    dhat,
    compounds2LASAGNAdsj[[patString]],
    compounds2LASAGNAovl[[patString]],
    4,
    4
  )
  
}
#indiIDstring,#

#ExperimentWithExtra,

#WSmat1,# it is generated inside main script with cbind(SmatTarget,SmatSource)
#WSmat2,
#setA,# disjoint set for bacteria belonging to REF COMMUNITY only
#setB,# disjoint set for bacteria belonging to SOURCE COMMUNITY only
#setC, # NULL or overlap set of bacteria that have been detected both in REF COMMUNITY and SOURCE COMMUNITY
#wHat,
#wRef,
#dref,
#dhat,
#cmpdsSetDisj,
#cmpdsSetOvl,
#nClBact,
#nClCPDS

####################################### YOU CAN CALL FUNCTION TO GENERATE LASAGNA PLOT #####################



load("Data/ModulesCompleteness.withModNames.rda")
load("Data/Module_Dictionary_keggID_Description_ModuleNames.rda")
str(Module_Names.df)
keggModules.inv<-Module_Names.df$ keggModulID
names(keggModules.inv)<-Module_Names.df$ ModuleDesc

keggModules<-Module_Names.df$ ModuleDesc
names(keggModules)<-Module_Names.df$ keggModulID

keggModules[c("M00019","M00060")]
patd(keggModules.vec)

keggModules[sub('_cm$',"",colnames(lasagna01Toplot[[patString]])[1:N])]

#M00019 
#"Valine--isoleucine biosynthesis, pyruvate => valine -- 2-oxobutanoate => isoleucine" 
#M00060 
#"KDO2-lipid A biosynthesis, Raetz pathway, LpxL-LpxM type" 

save(keggModules,keggModules.inv,file="Data/keggModulesDescription.rda")
