### checks "-- removing the lower 10% of variables based on variance" : how does it work
### improvements : create also pcatoolsRes[[i]][["plotCHEMnames"]]
rm(list=ls())
ls()
setwd("~/deconvolve_github_persicomaria/FULL/codechuncks/")
getwd()

load("Data/toPCAplotScenario1b.rda")
load("Data/deconvolveResultScenario1b.rda")
load("Data/prototype_scenario1_2.rda")

load("./Data/CHEMnamsKEGGCMPDwithGlycansWithInv.rda")
library(PCAtools)

pcatoolsRes=list()
allcmpdfFromPCsLdgs=list()

for (i in 1:22){
  
  patString=paste('pat',i,sep="") 
  
  NEWdataDvectors= t(as.matrix(toPCAplotScenario1b[[i]]))  
  #NEWdataDvectors[,1:5]
  #              C00469     C00084    C00473 C00376 C05577
  #dref_pat32        0 0.00000000 -2.075876      0      0
  #dstart_pat32      0 0.01842088 -5.584506      0      0
  #drebal_pat32      0 0.77007171 -2.383792      0      0
  
  groups <-rep(0, dim(NEWdataDvectors)[1])
  
  groups[1]<-"lightgreen" # the metabolic potential for patlthy individual
  
  groups[2]<-"black" # the metabolic potential for the closest diseased patient (CRC patient)
  
  groups[3]<-"brown" #the metabolic potential for the individual who shifted towards the disease
  
  names(groups)<-rownames(NEWdataDvectors)
  
  mymetadata=data.frame('groups'=groups)
  
  pcadata <-as.matrix(toPCAplotScenario1b[[i]]) 
  
  #-- removing the lower 10% of variables based on variance
  pcatoolsRes[[i]] <- pca(pcadata, metadata = mymetadata, removeVar = 0.1)
  rownames(pcatoolsRes[[i]]$loadings)<-rownames(pcatoolsRes[[i]]$loadings)
  
  pcatoolsRes[[i]][["plot"]]=list()
  
  minV<-ceiling(min(pcatoolsRes[[i]]$rotated[,1:2]))
  maxV<-floor(max(pcatoolsRes[[i]]$rotated[,1:2]))
  
  pl<-biplot(pcatoolsRes[[i]],
             showLoadings = T,
             labSize = 3,
             pointSize = 3,
             sizeLoadingsNames = 3,
             max.overlaps = 16,
             
             lab=c(paste0('drefHindi_',prototype_scenario1_2[i]),
                   paste0('dstart_',i),
                   paste0('dHat_',i)
             ), 
             colLoadingsArrows="grey", 
             colby = 'groups',
             colkey = c(lightgreen = 'lightgreen',black = "black", brown='brown'),
             ylim=c(minV-10, maxV+10),
             xlim=c(minV-10, maxV+10)
  )
  pcatoolsRes[[i]][["plot"]]<-pl
  
  loadings <- getLoadings(pcatoolsRes[[i]])
  
  # Extract loadings for PC1, PC2, and PC3
  PC1_loadings <- abs(loadings$PC1)
  PC2_loadings <- abs(loadings$PC2)
  PC3_loadings <- abs(loadings$PC3)
  
  # Get the indices that meet the conditions for each principal component
  indices_PC1 <- which(PC1_loadings > 0.1)
  indices_PC2 <- which(PC2_loadings > 0.1)
  indices_PC3 <- which(PC3_loadings > 0.1)
  
  # Combine the indices using union
  combined_indices <- union(indices_PC1, union(indices_PC2, indices_PC3))
  
  # Get the row names that correspond to the combined indices
  final_variables <- rownames(loadings)[combined_indices]
  allcmpdfFromPCsLdgs[[patString]] <-final_variables
  # Print the final variables
  #print(final_variables)
  
}
str(allcmpdfFromPCsLdgs)
#$ pat1 : chr [1:29] "C16236" "C16239" "C01367" "C01368" ...
#$ pat2 : chr [1:45] "C16236" "C16239" "C01367" "C01368" ...

save(pcatoolsRes,file="./Data/pcatoolsRes_1b.rda")
save(allcmpdfFromPCsLdgs,file="./Data/allcmpdfFromPCsLdgs_exp1b.rda")

plot(pl)
CHEMnamsKEGGCMPD[allcmpdfFromPCsLdgs[[patString]]]

plot(pcatoolsRes[[11]][["plot"]])


