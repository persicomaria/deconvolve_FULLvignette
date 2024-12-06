library(PCAtools)
rm(list=ls())
ls()
#setwd("~/deconvolve_github_persicomaria/FULL/codechuncks/")
getwd()

load("./Data/newNAMSandINVnams.updated.rda")
load("./Data/prototype_scenario1_2_reverse_afterKOSbySPEnorm.rda")

load("./Data-NotInGithub/deconvolveResultScenario_reverseA.rda")
load("./Data-NotInGithub/inputdata2VisualFxPCAtraj_reverseA.rda")

load("./Data-NotInGithub/shared_reverseA.rda")
load("./Data-NotInGithub/case.specific_reverseA.rda")
load("./Data-NotInGithub/ref.specific_reverseA.rda")
load("./Data-NotInGithub/setdiffEXTRAS.hea.list_reverseA.rda")

heaString='hea2'
dim(inputdata2VisualFxPCAtraj[[heaString]][["hat.hea.xtrs"]])

str(deconvolveResultScenario_ReverseA)
str(inputdata2VisualFxPCAtraj)

deconvolveResultScenario1b_Reverse<-deconvolveResultScenario_ReverseA

unlist(lapply(deconvolveResultScenario1b_Reverse, function(x) which(grepl("Fusobacterium_nucleatum",newNAMS[names(x$wHat_ReverseORReverseInt)]))))
# 0 because I am in reverse A


############################################# CREATING THRESHOLDING LIST TO ENABLE INSPECTION OF BACTERIA WHOSE RELATIVE ABUNDANCE CHANGED
############################################# UP OR DOWN THRESHOLD #############################################################
#diff.vec=list()

#for (i in 1:32){
#  heaString=paste('hea',i,sep="") 
#  diff.vec[[heaString]]=list()
#  for (thresh in c(0.05,0.09,0.15,2,2.5,3,5)){
#    cat("this is the threshold: ",thresh,"\n")
    
    #patString=paste('pat',prototype_scenario1_2_reverse[i],sep="")
    
#    diff.vec[[heaString]][[as.character(thresh)]]=list()
    
#    diff.vec.tmp=abs(deconvolveResultScenario1b_Reverse[[heaString]]$wHat_ReverseORReverseInt - deconvolveResultScenario1b_Reverse[[heaString]]$wstart)
    
#    diff.vec[[heaString]][[as.character(thresh)]]=names(deconvolveResultScenario1b_Reverse[[heaString]]$wHat_ReverseORReverseInt)[diff.vec.tmp >= thresh]
#  }
#}

#str(diff.vec)

############################## VISUALIZE BY PCA ON SWMAT #################################################################################################
############################################ PCA PLOT TO UNDERSTAND THE SHIFT AND ASSOCIATIONS BETWEEN COMPOUND AND CHOSEN BACTERIA ######################
##########################################################################################################################################################

#### first create a selection based on an arbitrary cutoff to filter out the species whose rel abundances did not change more than the chosen cutoff


library(PCAtools)

pcatoolsRes=list()
PCAbacteria_allcmpdFromPCsLdgs=list()
toplotByHindScenario1b_reverse_digitalizedBacteria<-list()

Afin.list<-list()
toplot_FIN<-list()

for (i in 1:32){

  toplotByHindScenario1b_reverse_digitalizedBacteria[[i]]<-list()
  heaString=paste('hea',i,sep="") 
  patString=paste('pat',prototype_scenario1_2_reverse[i],sep="")
  
  Afin.list[[heaString]]<-list()
  
  ########## ESTIMATED COMMUNITY
  hat_len<-sum(
    dim(inputdata2VisualFxPCAtraj[[heaString]][["hat.hea.shrd"]])[2],
    #dim(inputdata2VisualFxPCAtraj[[heaString]][["hat.hea.intxtrs"]])[2],
    dim(inputdata2VisualFxPCAtraj[[heaString]][["hat.hea.spcfc"]])[2], 
    dim(inputdata2VisualFxPCAtraj[[heaString]][["hat.hea.xtrs"]])[2]
  )
  
  estimated.swmat.df=cbind(inputdata2VisualFxPCAtraj[[heaString]][["hat.hea.shrd"]],
                           #inputdata2VisualFxPCAtraj[[heaString]][["hat.hea.intxtrs"]],
                           inputdata2VisualFxPCAtraj[[heaString]][["hat.hea.spcfc"]], 
                           inputdata2VisualFxPCAtraj[[heaString]][["hat.hea.xtrs"]]
  )
  
  
  cat("estimated:",hat_len,"\n")
  
  cat("dim df of estimated:",dim(estimated.swmat.df),"\n")
  cat("estimated, component shrd:",length(colnames(inputdata2VisualFxPCAtraj[[heaString]][["hat.hea.shrd"]])),"\n")
  #cat("estimated, component int with extras:",length(colnames(inputdata2VisualFxPCAtraj[[heaString]][["hat.hea.intxtrs"]])),"\n")
  cat("estimated, component specific:",length(colnames(inputdata2VisualFxPCAtraj[[heaString]][["hat.hea.spcfc"]])),"\n")
  cat("estimated, component extras w/o intersection:",length(colnames(inputdata2VisualFxPCAtraj[[heaString]][["hat.hea.xtrs"]])),"\n")
  
  ########## ORIGINAL COMMUNITY
  start_len<-sum(
    dim(inputdata2VisualFxPCAtraj[[heaString]][["start.hea.shrd"]])[2],
    #dim(inputdata2VisualFxPCAtraj[[heaString]][["start.hea.intxtrs"]])[2] ,
    dim(inputdata2VisualFxPCAtraj[[heaString]][["start.hea.spcfc"]])[2] ,
    dim(inputdata2VisualFxPCAtraj[[heaString]][["start.hea.xtrs"]])[2]
  )
  
  start.swmat.df=cbind(
    inputdata2VisualFxPCAtraj[[heaString]][["start.hea.shrd"]],
    #inputdata2VisualFxPCAtraj[[heaString]][["start.hea.intxtrs"]] ,
    inputdata2VisualFxPCAtraj[[heaString]][["start.hea.spcfc"]] ,
    inputdata2VisualFxPCAtraj[[heaString]][["start.hea.xtrs"]]
  )
  
  cat("start:",start_len,"\n")
  
  cat("dim df of start:",dim(start.swmat.df),"\n")
  cat("start, component shrd:",length(colnames(inputdata2VisualFxPCAtraj[[heaString]][["start.hea.shrd"]])),"\n")
  #cat("start, component int with extras:",length(colnames(inputdata2VisualFxPCAtraj[[heaString]][["start.hea.intxtrs"]])),"\n")
  cat("start, component specific:",length(colnames(inputdata2VisualFxPCAtraj[[heaString]][["start.hea.spcfc"]])),"\n")
  cat("start, component extras w/o intersection:",length(colnames(inputdata2VisualFxPCAtraj[[heaString]][["start.hea.xtrs"]])),"\n")
  
  stopifnot(start_len == hat_len)
  ##########    REFERENCE COMMUNITY
  ref_len<-sum(
    dim(inputdata2VisualFxPCAtraj[[heaString]][["ref.shrd"]])[2] , 
    #dim(inputdata2VisualFxPCAtraj[[heaString]][["ref.intxtrs"]])[2] ,
    dim(inputdata2VisualFxPCAtraj[[heaString]][["ref.spcfc"]])[2]
  )
  
  cat("reference community had total number of bacteria equal to:",ref_len,"\n")
  
  ref.swmat.df=cbind(
    inputdata2VisualFxPCAtraj[[heaString]][["ref.shrd"]] , 
    #inputdata2VisualFxPCAtraj[[heaString]][["ref.intxtrs"]] ,
    inputdata2VisualFxPCAtraj[[heaString]][["ref.spcfc"]]
  )
  
  cat("ref community had total number of bacteria equal to:",ref_len,"\n")
  
  cat("dim df of ref:",dim(ref.swmat.df),"\n")
  cat("ref, component shrd:",length(colnames(inputdata2VisualFxPCAtraj[[heaString]][["ref.shrd"]])),"\n")
  #cat("ref, component intxtrs:",length(colnames(inputdata2VisualFxPCAtraj[[heaString]][["ref.intxtrs"]])),"\n")
  cat("ref, component spcfc:",length(colnames(inputdata2VisualFxPCAtraj[[heaString]][["ref.spcfc"]])),"\n")
  #cat("ref, component shrd:",length(colnames(inputdata2VisualFxPCAtraj[[heaString]][["ref.xtrs"]])),"\n")
  
  #####
  ref.remaining=colnames(inputdata2VisualFxPCAtraj[[heaString]][["ref.spcfc"]]) #colnames(ref.swmat.df) %w/o% ref.shared
  #ref.zeros=
  
  
  ### hat 
  
  spe.ss.hat<-c(
    colnames(inputdata2VisualFxPCAtraj[[heaString]][["hat.hea.shrd"]]),
    colnames(inputdata2VisualFxPCAtraj[[heaString]][["hat.hea.spcfc"]]),
    colnames(inputdata2VisualFxPCAtraj[[heaString]][["hat.hea.xtrs"]])
  )#,
  #'_hat',sep="" )
  
  ### start community
  spe.ss.start<-c(#paste0(c(
    colnames(inputdata2VisualFxPCAtraj[[heaString]][["start.hea.shrd"]]),
    colnames(inputdata2VisualFxPCAtraj[[heaString]][["start.hea.spcfc"]]),
    colnames(inputdata2VisualFxPCAtraj[[heaString]][["start.hea.xtrs"]])
  )#,
  #'_start',sep="" )
  
  ### ref 
  
  ref.shared=colnames(inputdata2VisualFxPCAtraj[[heaString]][["ref.shrd"]])#,'_ref',sep="")
  ref.remaining=colnames(inputdata2VisualFxPCAtraj[[heaString]][["ref.spcfc"]]) #colnames(ref.swmat.df) %w/o% ref.shared
  #
  
  ##################
  
  
  toplotByHindScenario1b_reverse_digitalizedBacteria[[i]]<-cbind(estimated.swmat.df[,spe.ss.hat],
                                                                 start.swmat.df[,spe.ss.start],
                                                                 ref.swmat.df[,c(ref.shared,ref.remaining)])
  dim(toplotByHindScenario1b_reverse_digitalizedBacteria[[i]])  
  cat("size of each GROUPS\n")
  cat("start\n")
  cat(length(spe.ss.start ),"\n")
  cat("hat\n")
  cat(length(spe.ss.hat ),"\n")
  cat("ref\n")
  cat(length(c(ref.shared,ref.remaining)),"\n")
  
  groups<-c(
    rep('hat',len=length(spe.ss.hat )),
    
    #rep('hat',len=hat_len ) ,    # sum of dim()[2]  
    rep('start',len=length(spe.ss.start )),
    #rep('start',len=start_len ) , 
    rep('ref',len=length(c(ref.shared,ref.remaining))) 
    #rep('ref',len=ref_len )
  )
  
  cat("GROUPS hat len \n")
  cat(length(spe.ss.hat ),"\n")
  
  cat("GROUPS start len \n")
  cat(length(spe.ss.start ),"\n")
  
  cat("GROUPS ref len \n")
  cat(length(c(ref.shared,ref.remaining) ),"\n")
  
  cat("GROUPS total len \n")
  cat(length(groups),"\n")
  
  #shared[[heaString]],
  #,
  
  subgroups<-c( rep('hat_shrd',len=length( colnames(inputdata2VisualFxPCAtraj[[heaString]][["hat.hea.shrd"]]) )) ,
                
                rep('hat_spcfc',len=length(colnames(inputdata2VisualFxPCAtraj[[heaString]][["hat.hea.spcfc"]])) ) ,
                
                rep('hat_xtrs',len=length(colnames(inputdata2VisualFxPCAtraj[[heaString]][["hat.hea.xtrs"]]))),
                
                rep('start_shrd',len=length(colnames(inputdata2VisualFxPCAtraj[[heaString]][["start.hea.shrd"]]))) ,
                
                rep('start_spcfc',len=length( colnames(inputdata2VisualFxPCAtraj[[heaString]][["start.hea.spcfc"]])))  ,
                
                rep('start_xtrs',len=length( colnames(inputdata2VisualFxPCAtraj[[heaString]][["start.hea.xtrs"]]))),#remember thaT wstart_Reverse <- c(wstart_Reverse,extraSpecies)
                
                rep('ref_shrd',len=length(colnames(inputdata2VisualFxPCAtraj[[heaString]][["ref.shrd"]])))  ,
                
                rep('ref_spcfc',len=length(colnames(inputdata2VisualFxPCAtraj[[heaString]][["ref.spcfc"]]) )) # here threshold does not hold
                
                
  )
  cat("SUBGROUPS\n")
  cat(length(subgroups),"\n")
  
  #NEWdataDvectors= t(as.matrix(toplotByHindScenario1b_reverse_digitalizedBacteria[[i]]))  
  #dim(NEWdataDvectors)
  #NEWdataDvectors[,1:5]
  #C00469 C00084        C00473 C00376 C05577
  #1125630_start      0      0  0.000000e+00      0      0
  #411462_start       0      0  0.000000e+00      0      0
  #411487_start       0      0 -3.861008e-01      0      0
  #451640_start       0      0  0.000000e+00      0      0
  #1123263_start      0      0  0.000000e+00      0      0
  #1278306_start      0      0  0.000000e+00      0      0
  #537937_start       0      0  0.000000e+00      0      0
  #657322_start       0      0  0.000000e+00      0      0
  
  
  #names(groups)<-rownames(NEWdataDvectors)
  
  # this must hold: rownames(metadata) identical to colnames(pcadata)
  
  mymetadata=data.frame('groups'=groups,'subgroups'=subgroups)
  rownames(mymetadata)<-colnames((toplotByHindScenario1b_reverse_digitalizedBacteria[[i]])) #rownames(NEWdataDvectors)
  #head(mymetadata)
  #groups subgroups
  #537937_hat    hat  hat_shrd
  #435590_hat    hat  hat_shrd
  #435591_hat    hat  hat_shrd
  #411479_hat    hat  hat_shrd
  #367928_hat    hat  hat_shrd
  #483217_hat    hat  hat_shrd
  
  pcadata <-as.matrix(toplotByHindScenario1b_reverse_digitalizedBacteria[[i]]) 
  pcadata <- pcadata[which(rowSums(pcadata)!=0),]
  #-- removing the lower 10% of variables based on variance

  pcatoolsRes[[i]] <- PCAtools::pca(pcadata, metadata = mymetadata, removeVar = 0.1)
  #rownames(pcatoolsRes[[i]]$loadings)<-rownames(pcatoolsRes[[i]]$loadings)
  
  pcatoolsRes[[i]][["plot"]]=list()
  
  #minV<-ceiling(min(pcatoolsRes[[i]]$rotated[,1:2]))
  #maxV<-floor(max(pcatoolsRes[[i]]$rotated[,1:2]))
  #i=2
  
  
  y=pcatoolsRes[[i]]$rotated
  minmaxes=data.frame(c(min(y[,1]),min(y[,2]),max(y[,1]),max(y[,2])))
  rownames(minmaxes)<-c("minPC1","minPC2","maxPC1","maxPC2")
  
  #minmaxes<-data.frame(lapply( y,function(y) c(min(y[,1]),min(y[,2]),max(y[,1]),max(y[,2]))))
  rownames(minmaxes)<-c("minPC1","minPC2","maxPC1","maxPC2")
  
  mins=apply(as.data.frame(minmaxes[c(1,2),1]),1,min)
  mins
  
  maxes=apply(as.data.frame(minmaxes[c(3,4),]),1,max)
  maxes
  xlims<-c(mins[1],maxes[1])
  ylims<-c(mins[2],maxes[2])
  
  pl<-PCAtools::biplot(pcatoolsRes[[i]],
                       showLoadings = T,
                       labSize = 4.5,
                       pointSize = 3,
                       sizeLoadingsNames = 3.5,
                       lengthLoadingsArrowsFactor = 0.5,
                       ntopLoadings = 5,
                       max.overlaps = 60,
                       
                       #lab=c(newNAMS[ s1],
                       #     newNAMS[ s2],
                       #    newNAMS[ s1],
                       #   newNAMS[ s2]
                       #), 
                       colLoadingsArrows="grey", 
                       colby = 'subgroups', # turquoise grey40 darkgreen blue orange lightgreen
                       colkey = c(
                         hat_shrd = "darkolivegreen3",
                         #hat_intxtrs = 'gold3',
                         hat_spcfc='blue',
                         hat_xtrs= 'orange',
                         
                         start_shrd='darkgreen',
                         #start_intxtrs='salmon',
                         start_spcfc='navy',
                         start_xtrs='gray40', #they were zeros
                         
                         ref_shrd='lightgreen',
                         #ref_intxtrs='gold',
                         ref_spcfc='violet'),
                       
                       #colkey = c(hat = "darkolivegreen3", start = 'darkgreen',ref='lightgreen'),
                       ylim=ylims,#c(-4, 2.5),
                       xlim=xlims#c(-15, 15)
  )
  
  
  A1<-t(toplotByHindScenario1b_reverse_digitalizedBacteria[[i]][rownames(pcatoolsRes[[i]]$loadings),])*pcatoolsRes[[i]]$loadings[,1] # weighted by PCA1
  A2<-t(toplotByHindScenario1b_reverse_digitalizedBacteria[[i]][rownames(pcatoolsRes[[i]]$loadings),])*pcatoolsRes[[i]]$loadings[,2] # weighted by PCA2
  Afin<-A1+A2
  impmetab<-apply(Afin, 1, function(x) names(sort(abs(x), decreasing=T)[1:5]))
  dim(impmetab)
  #impmetab[,1:6]
  #      457424_hat 537937_hat 264199_hat 435590_hat 702459_hat
  #[1,] "C06032"   "C01050"   "C06032"   "C01050"   "C01050"  
  #[2,] "C16146"   "C01944"   "C03680"   "C08620"   "C06032"  
  #[3,] "C06240"   "C06032"   "C15812"   "C06240"   "C07277"  
  #[4,] "C00123"   "C15812"   "C00123"   "C06032"   "C06250"  
  #[5,] "C03511"   "C02504"   "C05539"   "C00582"   "C00618"
  
  #head( unique(as.vector(impmetab)))
  #[1] "C06032" "C16146" "C06240" "C00123" "C03511" "C01050"
  #length( unique(as.vector(impmetab)))
  
  
  Afin.list[[heaString]][["matrix"]]<-list()
  Afin.list[[heaString]][["cpds"]]<-list()
  
  Afin<-Afin[,unique(as.vector(impmetab))]
  Afin.list[[heaString]][["matrix"]]<-Afin
  Afin.list[[heaString]][["cpds"]]<-unique(as.vector(impmetab))
  
  # data structure input for spatial clustering 
  toplot_FIN[[i]]<-list()
  wstartSet<-spe.ss.start
  whatSet<-spe.ss.hat
  wrefSet<-c(ref.shared,ref.remaining)
  
  toplot<-as.matrix(pcatoolsRes[[i]]$rotated[,1:2])
  MrefSet<-toplot[wrefSet,] #intersect(wrefSet,rownames(toplot))
  rownames(MrefSet)<-gsub("_ref","",rownames(MrefSet))
  
  MstartSet<-toplot[wstartSet,]#intersect(wstartSet,rownames(toplot))
  rownames(MstartSet)<-gsub("_start","",rownames(MstartSet))
  
  MhatSet<-toplot[whatSet,]#intersect(whatSet,rownames(toplot))
  rownames(MhatSet)<-gsub("_hat","",rownames(MhatSet))
  
  tmp<-merge(MrefSet, MstartSet,  by = 'row.names', all = TRUE)
  rownames(tmp)<-tmp$Row.names
  tmp=tmp[,-1]
  
  toplot_fin<-merge(tmp, MhatSet, by = 'row.names', all = TRUE)
  toplot_fin[is.na(toplot_fin)] <- 0 
  
  rownames(toplot_fin)<-toplot_fin[,1]
  toplot_FIN[[i]]<-toplot_fin[,-1]
  
  #load("./Data/CHEMnamsKEGGCMPDwithGlycansWithInv.rda")
  #load("./Data/NAMSandNAMSinv.updated.rda")
  #colnames(df_filtered2)<-CHEMnamsKEGGCMPD[colnames(df_filtered2)]
  #row2_labels<-gsub("_hat","",gsub("_ref","",gsub("_start","",rownames(df_filtered2)) ) )
  #newNAMS[row2_labels]
  #rownames(df_filtered2)<-paste(newNAMS[row2_labels],'_',rownames(df_filtered2),sep="")
  
  pcatoolsRes[[i]][["plot"]]<-pl
  #heaString=paste('hea',i,sep="") 
  #fileName=paste('pca_SWmat_Wed9stOct24xylimZoomIn_', heaString,'.bis.pdf',sep="")
  #pdf(fileName, width =20, height=26)
  
  #plot(pl)
  #dev.off()
  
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
  PCAbacteria_allcmpdFromPCsLdgs[[heaString]] <-final_variables
  # Print the final variables
  #print(final_variables)
  #fileName=paste('pca_SWmat_xylimDefault_ChoosenThreshold005', heaString,'.pdf',sep="")
  
  #fileName=paste('pca_SWmat_xylimDefault_noSelection_', heaString,'.pdf',sep="")
  #pdf(fileName, width =20, height=26)
  #
  #plot(pl)
  #dev.off()
}

save(PCAbacteria_allcmpdFromPCsLdgs,file="swmatPCA_bacteria_allcmpdFromPCsLdgs.rda")
save(pcatoolsRes,file="pcatoolsRes_swmatPCAbacteria.rda")
save(Afin.list,file="Afin.RAWbyLdgsMatList.rda")
########################################### end for SWmat pca full dataset ########################################
###################################################################################################################
"467531"->"cmpdC=1234:143,98"

# Create an empty hash table
#generateHashBactCmpdsPerCase<-function(){
#  h <- hash()
  
  # Iterate over the rows of the data frame
 # for (i in 1:nrow(df)) {
  #  cat(i,"\n")
   # if(i==1){next;}
    #if(is.na( df[i, 4])){next;}
    #key <- #paste(info1, df[i, 4], sep="_")  # Incorporate info1 into the key
    #cat(key,"\n")
    # Check if the key is not NA and starts with a capital "K"
    #if (!is.na(key) && substr(df[i, 4], 1, 1) == "K") {
      # If the key is already in the hash table, increment the count
     # if (has.key(key, h)) {
      #  h[[key]] <- h[[key]] + 1
      #} else {
        # If the key is not in the hash table, initialize the count to 1
       # h[[key]] <- 1
      #}
    #}#else if(df[i, 4] == NA){
    #next;
  #}
  #}
  
  #return(h)
#}

###################### TABLE OF ASSOCIATIONS BACTERIA COMPOUNDS #################################################
####################### AT COHORT LEVEL ########################################################################

#Afin.list<-list()
hash_metabo_bact_cohort<-list()

BACTERIAinWirbelCohort.SameFilterLasagnaApplied<-c()
KEGGCOMPOUNDSinWirbelCohort.SameFilterLasagnaApplied<-c()

list_select=list()
thresh=2.5
#list_select[[heaString]][[as.character(thresh)]]=list()

for (i in 1:32){
  heaString=paste('hea',i,sep="")
  heaString
  
  hash_metabo_bact_cohort[[heaString]]=list()

  tolasagnaplot<-  cbind(
    inputdata2VisualFxPCAtraj[[heaString]][["start.hea.shrd"]],
    #inputdata2VisualFxPCAtraj[[heaString]][["start.hea.intxtrs"]] ,
    inputdata2VisualFxPCAtraj[[heaString]][["start.hea.spcfc"]] ,
    inputdata2VisualFxPCAtraj[[heaString]][["start.hea.xtrs"]],
    
    inputdata2VisualFxPCAtraj[[heaString]][["hat.hea.shrd"]],
    #inputdata2VisualFxPCAtraj[[heaString]][["hat.hea.intxtrs"]],
    inputdata2VisualFxPCAtraj[[heaString]][["hat.hea.spcfc"]], 
    inputdata2VisualFxPCAtraj[[heaString]][["hat.hea.xtrs"]]  ,
    
    #refComponent[,selbactNamsAll]
    inputdata2VisualFxPCAtraj[[heaString]][["ref.shrd"]] , 
    ##inputdata2VisualFxPCAtraj[[heaString]][["ref.intxtrs"]] ,
    inputdata2VisualFxPCAtraj[[heaString]][["ref.spcfc"]]
  )
  
  idx.ref=grep('_ref',colnames(tolasagnaplot))
  refComponent=tolasagnaplot[ ,idx.ref] 
  
  sel<-which(abs(colSums(refComponent))>20)
  
  list_select[[heaString]][[as.character(thresh)]]<-tolasagnaplot[sel,]
}

thresholds = c(2.5)
for(thresh in thresholds)
{
  final_matrix<-matrix(0, nrow=length(cmpds_final), ncol=length(bacteria_final))
  colnames(final_matrix)<-bacteria_final
  rownames(final_matrix)<-cmpds_final
  
  for (i in names(list_select))
  {
  cmpds_final<-unique(unlist(lapply(list_select, function(x) rownames(x[[as.character(thresh)]]))))
  bacteria_final<-unique(unlist(lapply(list_select, function(x) colnames(x[[as.character(thresh)]]))))
  
    j<-rownames(list_select[[i]][[as.character(thresh)]])
    cat(j)
    k<-colnames(list_select[[i]][[as.character(thresh)]])
    final_matrix[j,k]<-final_matrix[j,k]+1
  }# end for i
}#end for thresh


tmp_final_toplot<-final_matrix/length(list_select)
final_toplot<-tmp_final_toplot
final_toplot[tmp_final_toplot<0.25]<-0

final_toplot_FINAL<-final_toplot[which(rowSums(final_toplot)>0),which(colSums(final_toplot)>0)]
rownames(final_toplot_FINAL)<-CHEMnamsKEGGCMPD[rownames(final_toplot_FINAL)]
a<-stringr::str_split_fixed(colnames(final_toplot_FINAL),"_",2)
colnames(final_toplot_FINAL)<-paste0(newNAMS[a[,1]], "_",a[,2])

pdf("final_toplot_FINAL.pdf", width=70, height=15)
heatmap.2(final_toplot_FINAL, trace="none", col=colorRampPalette( c("white","grey","gold","orange","violetred1","magenta","brown"))(25), margins = c(22,22), cexCol = 1.2, cexRow = 1.5)
dev.off()

colorsFun=colorRampPalette( c("white","grey","gold","orange","violetred1","magenta","brown"))
define_colFun<-function(x)
{
  refN<-ceiling(max(abs(range(x))))
  breakN=seq.int(-refN, refN, length.out=8)
  col_fun = colorRampEVA(breakN,colorsFun(7))
  return(col_fun)
}

col_fun<-define_colFun(x=as.vector(final_toplot_FINAL))

hmD<-Heatmap(matrix = final_toplot_FINAL,
             col=col_fun,
            
             row_dend_side = "left",
             row_dend_width = unit(6, "cm"),
             show_row_dend = TRUE,
             row_dend_reorder = F,
             
             show_column_dend=TRUE,

             column_split =  a[,2],
             row_gap = unit(3, "mm"), column_gap = unit(3, "mm"), border = TRUE,
             column_dend_reorder = FALSE,
             row_names_gp = gpar( fontfamily="sans",#
                                  fontsize = 9.5  #
             ),
             
             column_names_gp = gpar(#
               fontsize = 8,
               col = 'black'
             ),
             
             rect_gp = gpar(col = "black",lw=0.1),
             na_col = "grey70",
             
             
             show_row_names = TRUE,
             
             row_names_side="left",

             
             column_names_rot = 45


)






#################################################################################################################
diff.vec[[heaString]][["0.05"]]
#[1] "559292"  "457424"  "537937"  "264199"  "435590"  "702459"  "411476"  "435591"  "411479"  "367928"  "1384484" "680646" 
#[13] "411470"  "657322"  "411477"  "862965"  "411460"  "428128"  "547043"  "411461"  "657317"  "536231"  "411466"  "471870" 
#[25] "411462"  "1203611" "471875"  "657314"  "28118"   "537011"  "1349822" "679935"  "592028"  "762966"  "349741"  "515620" 
#[37] "411463"  "445970"  "445972"  "622312"  "61171"   "649757"  "658081"  "1118060" "2585118" "658088"  "658655"  "658087" 
diff.vec[[heaString]][["2.5"]]

choosenThresh=2.5
i=2
heaString=paste('hea',i,sep="")
heaString

tolasagnaplot<-  cbind(
    inputdata2VisualFxPCAtraj[[heaString]][["start.hea.shrd"]],
    #inputdata2VisualFxPCAtraj[[heaString]][["start.hea.intxtrs"]] ,
    inputdata2VisualFxPCAtraj[[heaString]][["start.hea.spcfc"]] ,
    inputdata2VisualFxPCAtraj[[heaString]][["start.hea.xtrs"]],
  
  
  inputdata2VisualFxPCAtraj[[heaString]][["hat.hea.shrd"]],
                           #inputdata2VisualFxPCAtraj[[heaString]][["hat.hea.intxtrs"]],
                           inputdata2VisualFxPCAtraj[[heaString]][["hat.hea.spcfc"]], 
                           inputdata2VisualFxPCAtraj[[heaString]][["hat.hea.xtrs"]]  ,
  
  #refComponent[,selbactNamsAll]
    inputdata2VisualFxPCAtraj[[heaString]][["ref.shrd"]] , 
    ##inputdata2VisualFxPCAtraj[[heaString]][["ref.intxtrs"]] ,
    inputdata2VisualFxPCAtraj[[heaString]][["ref.spcfc"]]
  
  )

dim(tolasagnaplot)

wHat=deconvolveResultScenario1b_Reverse[[heaString]]$wHat_ReverseORReverseInt
wstart=deconvolveResultScenario1b_Reverse[[heaString]]$wstart
wref=deconvolveResultScenario_ReverseA[[heaString]]$wref


dstart=deconvolveResultScenario1b_Reverse[[heaString]]$dstart
dHat=deconvolveResultScenario1b_Reverse[[heaString]]$dHat_ReverseORReverseInt
dref=deconvolveResultScenario1b_Reverse[[heaString]]$dref

###################################################################################################################

library("ComplexHeatmap")
library(dendextend)
library(RColorBrewer)
#library(viridisLite)
library(circlize)

source("./generateLasagnaSSTorMST.v41.R")

############## generating selection for ref ################################################################
refComponent=cbind(inputdata2VisualFxPCAtraj[[heaString]][["ref.shrd"]] , 
                   #inputdata2VisualFxPCAtraj[[heaString]][["ref.intxtrs"]] ,
                   inputdata2VisualFxPCAtraj[[heaString]][["ref.spcfc"]])
sel<-which(abs(colSums(refComponent))>20)
sel

selbactNamsRef<-unique(stringr::str_split_fixed(colnames(refComponent)[sel],"_",2)[,1])
selbactNamsRef
selbactNamsRefstring<-colnames(refComponent)[which(stringr::str_split_fixed(colnames(refComponent),"_",2)[,1]%in%selbactNamsRef)]
selbactNamsRefstring

#iid.shrd=which(colnames(inputdata2VisualFxPCAtraj[[heaString]][["ref.shrd"]]) %in% selbactNamsAll)

#iid.spcfc=which(colnames(inputdata2VisualFxPCAtraj[[heaString]][["ref.spcfc"]])%in% selbactNamsAll)

#ref.sel=union(colnames(inputdata2VisualFxPCAtraj[[heaString]][["ref.shrd"]])[iid.shrd],
      #colnames(inputdata2VisualFxPCAtraj[[heaString]][["ref.spcfc"]])[iid.spcfc] )
choosenThresh=2

hm<-generateLasagnaFromWSmat(#sSTnoOvl_nSTwithOvl='sSTnoOvl',
 #'hea2',
 #'
  WSmat1 = tolasagnaplot,
  ExtraSpeciesSet = NULL, # here I am in reverse A
  
  start_shrd=colnames(inputdata2VisualFxPCAtraj[[heaString]][["start.hea.shrd"]]),
  start_spcfc=colnames(inputdata2VisualFxPCAtraj[[heaString]][["start.hea.spcfc"]]) ,
  start_xtrs=colnames(inputdata2VisualFxPCAtraj[[heaString]][["start.hea.xtrs"]]),

  hat_shrd=colnames(inputdata2VisualFxPCAtraj[[heaString]][["hat.hea.shrd"]]) ,
  hat_spcfc=colnames(inputdata2VisualFxPCAtraj[[heaString]][["hat.hea.spcfc"]]),
  hat_xtrs=colnames(inputdata2VisualFxPCAtraj[[heaString]][["hat.hea.xtrs"]]),

  ref_shrd=colnames(inputdata2VisualFxPCAtraj[[heaString]][["ref.shrd"]])  ,
  ref_spcfc=colnames(inputdata2VisualFxPCAtraj[[heaString]][["ref.spcfc"]]) ,  

  wstart , 
  wHat,
  wref,
  dstart,
  dHat,
  dref,
  cmpdsSetLdgs01=PCAbacteria_allcmpdFromPCsLdgs[[heaString]],
  #compounds2LASAGNAovl[[patString]],
  nClBact = 4,
  nClCPDS = 4,
  thresh
  #selectedSpeciesByRelAbuChangeStartHat = diff.vec[[heaString]][[as.character(choosenThresh)]],
  #selectedSpeciesByColSumsThreshRef = selbactNamsRefstring
)

choosenThresh=as.character(2.5)
fileName=paste(heaString,'lasagnaplot_',choosenThresh,'.pdf',sep="")
pdf(fileName, width =22, height=26)
#return(list( hm.full, )
plot(hm)
dev.off()


#load("./Data/Smat_reverseA.rda")
##################################################  swmat pca same filter used in previous lasagna plot 14/15 nov 2024################################################################
i=2
dim(toplotByHindScenario1b_reverse_digitalizedBacteria[[i]])
ChoosenThreshold=as.character(2.5)

cat("now the size of each SUBGROUPS\n")

cat("hat_shrd\n")
shared.thresh=shared[[heaString]][ shared[[heaString]] %in% diff.vec[[heaString]][[ChoosenThreshold]]]
cat(length(shared.thresh),"\n") 


specific.thres=case.specific[[heaString]][ case.specific[[heaString]] %in% diff.vec[[heaString]][[ChoosenThreshold]]]
cat("hat_spcfc\n")
cat(length(specific.thres),"\n") 

xtrs.thres=setdiffEXTRAS.hea.list[[heaString]][setdiffEXTRAS.hea.list[[heaString]] %in%  diff.vec[[heaString]][[ChoosenThreshold]] ]
cat("hat_xtrs\n")
cat(length(xtrs.thres),"\n") 

reducedByThres.ref.shared=paste(ref.shared,'_ref',sep="")
ref.remaining=colnames(inputdata2VisualFxPCAtraj[[heaString]][["ref.spcfc"]])
cat("ref_shrd\n")
cat(length(reducedByThres.ref.shared),"\n")
cat("ref_spcfc\n")
cat(length(ref.remaining),"\n")


cat("SUBGROUPS total len \n")
tot=2*(length(shared.thresh)+length(specific.thres)+length(xtrs.thres))+(length(reducedByThres.ref.shared)+length(ref.remaining))#colnames(ref.specific[[patString]])
cat(tot,"\n")

subgroups<-c( rep('hat_shrd',len=length(shared.thresh )) ,
              
              rep('hat_spcfc',len=length(specific.thres) ) ,
              
              rep('hat_xtrs',len=length(xtrs.thres)),
              
              rep('start_shrd',len=length(shared.thresh)) ,
              
              rep('start_spcfc',len=length(specific.thres))  ,
              
              rep('start_xtrs',len=length(xtrs.thres)),#remember thaT wstart_Reverse <- c(wstart_Reverse,extraSpecies)
              
              rep('ref_shrd',len=length(reducedByThres.ref.shared))  ,
              
              rep('ref_spcfc',len=length(ref.remaining) ) # here threshold does not hold
              
              
)
cat("SUBGROUPS\n")
cat(length(subgroups),"\n")

pcadata <-as.matrix(toplotByHindScenario1b_reverse_digitalizedBacteria[[i]]) 

#selecting only those bacteria whose profile is variable enough
sel<-which(abs(colSums(pcadata))>30)
selbactNams<-unique(stringr::str_split_fixed(colnames(pcadata)[sel],"_",2)[,1])

selbactNamsAll<-colnames(pcadata)[which(stringr::str_split_fixed(colnames(pcadata),"_",2)[,1]%in%selbactNams)]

pcadata_sel<-pcadata[,selbactNamsAll]
colnames(pcadata_sel)<-paste(newNAMS[stringr::str_split_fixed(selbactNamsAll, "_", 2)[,1]],stringr::str_split_fixed(selbactNamsAll, "_", 2)[,2], sep="_")
mymetadata_sel<-mymetadata[selbactNamsAll,]
rownames(mymetadata_sel)<-colnames(pcadata_sel)

#-- removing the lower 10% of variables based on variance
pcatoolsRes[[i]] <- pca(pcadata_sel, metadata = mymetadata_sel, removeVar = 0.1)

pca_metabo <- pca(t(pcadata_sel), removeVar = 0.1)
#rownames(pcatoolsRes[[i]]$loadings)<-rownames(pcatoolsRes[[i]]$loadings)
selmetabo<-rownames(pca_metabo$rotated[which(abs(pca_metabo$rotated[,1])>50),])

load("./Data/CHEMnamsKEGGCMPDwithGlycansWithInv.rda")
load("./Data/NAMSandNAMSinv.updated.rda")

pcadata_sel_metabo<-pcadata_sel[selmetabo,]
rownames(pcadata_sel_metabo)<-  CHEMnamsKEGGCMPD[selmetabo]

pca_metabo2 <- pca(t(pcadata_sel_metabo), removeVar = 0.1)

pcatoolsRes[[i]][["plot"]]=list()

minV<-ceiling(min(pcatoolsRes[[i]]$rotated[,1:2]))
maxV<-floor(max(pcatoolsRes[[i]]$rotated[,1:2]))
#i=2
source("mybiplotdebug1bis.R")
plt<-mybiplotdebug(   pcatoolsRes[[i]],
                      mysel_cl5,#vector of indices
                      showLoadings = T,
                      labSize = 4.5,
                      pointSize = 3,
                      sizeLoadingsNames = 2.5,
                      lengthLoadingsArrowsFactor = 0.5,
                      ntopLoadings = 5,
                      max.overlaps = 300,
                      
                      lab = rownames(pcatoolsRes[[i]]$rotated),
                      selectLab=rownames(pcatoolsRes[[i]]$rotated)[ mysel_cl5],
                      #c(newNAMS[ s1],
                      #     newNAMS[ s2],
                      #    newNAMS[ s1],
                      #   newNAMS[ s2]
                      #), 
                      colLoadingsArrows="grey", 
                      colby = 'subgroups',#pcatoolsRes[[i]]$metadata$subgroups[which(newnams %in% names(which(hclusgrp==cl_id)))], # turquoise grey40 darkgreen blue orange lightgreen
                      colkey = c(
                        hat_shrd = "darkolivegreen3",
                        #hat_intxtrs = 'gold3',
                        hat_spcfc='blue',
                        hat_xtrs= 'orange',
                        
                        start_shrd='darkgreen',
                        #start_intxtrs='salmon',
                        start_spcfc='navy',
                        start_xtrs='gray40', #they were zeros
                        
                        ref_shrd='lightgreen',
                        #ref_intxtrs='gold',
                        ref_spcfc='violet'),
                      
                      #colkey = c(hat = "darkolivegreen3", start = 'darkgreen',ref='lightgreen'),
                      ylim=c(-8.75, 0),
                      xlim=c(-18, 2)
)

clID=paste('cl',cl_id,sep = "")
clID
pcatoolsRes[[i]][[clID]]<-plt

fileName=paste('pcaTraj_SWmat_withLabelSelection_', clID,'_',heaString,'.pdf',sep="")
pdf(fileName, width =20, height=26)
#return(list( hm.disj, )
plot(pcatoolsRes[[i]][[clID]])
dev.off()
