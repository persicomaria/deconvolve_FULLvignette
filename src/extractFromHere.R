


str(Afin.list)
str(PCAbacteria_allcmpdFromPCsLdgs)
str(toplot_FIN)


save(toplotByHindScenario1b_reverse_digitalizedBacteria,file = "~/Deconvolve/Data/toplotByHindScenario_reverseA_Fri1stNov2024..rda")
save(pcatoolsRes,file = "~/Deconvolve/Data/pcatoolsRes.reverseA_Fri1stNov2024..rda")
save(PCAbacteria_allcmpdFromPCsLdgs,file="~/Deconvolve/Data/PCA_SWmat_ReverseA__Fri1stNov2024.cmpdFromPCsLdgsThresh01.rda")

save(Afin.list,file = "~/Deconvolve/Data/Afin.list.reverseA_Fri1stNov2024..rda")
save(toplot_FIN,file="toplot_FIN_reverseA_Fri1stNov2024.rda") #paste('toplot_fin_',heaString,'.rda',sep=""))

#A1<-t(toplotByHindScenario1b_reverse_digitalizedBacteria[[i]][rownames(pcatoolsRes[[i]]$loadings),])*pcatoolsRes[[i]]$loadings[,1] # weighted by PCA1
#A2<-t(toplotByHindScenario1b_reverse_digitalizedBacteria[[i]][rownames(pcatoolsRes[[i]]$loadings),])*pcatoolsRes[[i]]$loadings[,2] # weighted by PCA2
#Afin<-A1+A2 #sum of PCA1+PCA2
#dim(Afin)
# 273 3220 
#Afin[1:5,1:5]
#C01050        C00123        C02047        C02554        C02992
#457424_hat  2.182412e-02 -7.538256e-02  1.076169e-02  1.552674e-03 -1.733993e-05
#537937_hat -4.743942e-09 -1.102936e-09 -4.776210e-10  1.718587e-10 -3.427824e-13
#264199_hat  0.000000e+00 -2.695596e-09 -1.940796e-09 -6.300799e-11  8.101431e-13
#435590_hat -1.537371e-01 -3.005062e-02 -1.570144e-02  1.288300e-03  2.495246e-05
#702459_hat  5.784152e-02  1.353430e-02  1.851163e-03 -8.833028e-04 -9.385741e-06

#Afin[160:165,1:5]
#C01050        C00123        C02047        C02554        C02992
#1034346_start 0.0000000000 -9.583666e-05 -4.817985e-05  2.011727e-08  8.360813e-16
#658086_start  0.0001651343  6.671309e-04 -5.564728e-05 -1.196923e-07 -5.820065e-15
#552398_start  0.0001091824 -1.440689e-05 -1.992877e-05 -7.942189e-08 -3.611582e-16
#658657_start  0.0003965344 -2.170211e-04 -1.547469e-04  6.167110e-07 -2.804394e-15
#469610_start  0.0035190101 -9.840392e-04 -7.018913e-04  2.455797e-06  1.271999e-14
#1118060_start 0.0000000000  1.568620e-03 -1.253619e-03 -4.386199e-06 -1.588009e-14

#### 0. create folder for individual X where all the plots are saved
# choose your individual of interest
# choose a criterion for filtering and or zoom in in the results (change in rel abu or spatial pattern based cluster memberships)
heaString
i=32
thresh=2#0.05#0.1
ChoosenThreshold=as.character(thresh)
#Afin.list[[heaString]][["matrix"]]<-Afin
#### 1: heatmap of data structure Afin (rawdata weighted by pca loadings )...also create csv file and or hash data structure (using threshold based on change in relative abundance to restrict the size of input data)
rowlabels.TMP<-gsub("_hat","",gsub("_ref","",gsub("_start","",rownames(Afin)) ) )
idx.thresEqual2=which(rowlabels.TMP %in% diff.vec[[heaString]][[ChoosenThreshold]])
df<-Afin[idx.thresEqual2,]# it is already restricted to this compounds set: unique(as.vector(impbact))
dim(df)
View(df)

threshold.noise=0.01
#df_filtered <- df[apply(df, 1, function(row) all(abs(row) >= threshold.noise)), ]
#dim(df_filtered)

# Step 1: Zero out values below the threshold (in absolute value)
df[df < threshold.noise & df > -threshold.noise] <- 0

# Step 2: Remove rows where all values are zero
df_filtered1 <- df[rowSums(df != 0) > 0, ]
dim(df_filtered1)

df_filtered2 <- df_filtered1[,colSums(df_filtered1) > 0 ]
dim(df_filtered2)

# Print the filtered data frame
str(df_filtered2)
load("./Data/CHEMnamsKEGGCMPDwithGlycansWithInv.rda")
load("./Data/NAMSandNAMSinv.updated.rda")
colnames(df_filtered2)<-CHEMnamsKEGGCMPD[colnames(df_filtered2)]
row2_labels<-gsub("_hat","",gsub("_ref","",gsub("_start","",rownames(df_filtered2)) ) )
newNAMS[row2_labels]
rownames(df_filtered2)<-paste(newNAMS[row2_labels],'_',rownames(df_filtered2),sep="")
View(df_filtered2)


library(gplots)

fileName=paste('heatmap_SWmat_filtered_Fri1stNov24_',ChoosenThreshold,'_',heaString,'.pdf',sep="")
pdf(fileName, width =8, height=4)
heatmap.2(as.matrix(df_filtered2), col=colorRampPalette(c("blue","white","red"))(100), trace="none",Rowv = FALSE,dendrogram = "column", # Only column dendrogram
          cexRow = 0.45,          # Reduce the size of row labels
          cexCol = 0.45,
          srtCol = 45,           # Set column labels at 45-degree angle
          adjCol = c(1, 1),
          margins = c(10, 10),
          lhei=c(3,10), keysize=0.8, #key.par = list(cex=0.5),
          #keysize = 0.8,           # Reduce the size of the color key
          #lwid=c(1,9),
          key.par = list(cex = 0.5))
#mtext(side = 2, at = seq(from = 0.5, to = 3.5, length.out = length(row2_labels)),
#text =as.vector(newNAMS[row2_labels]), las = 1, cex = 0.8, adj = 1,line=-2)

dev.off()

#### 2: pca swmat and my customized version of biplot function (using threshold based on change in relative abundance to restrict the size of input data)

# Load tidyr package
library(tidyr)
library(dplyr)

library(ggplot2)

library(grid)  # Needed for the arrow function

source("mybiplotdebug1bis.R")

str(pcatoolsRes[[i]])

A<-as.matrix(pcatoolsRes[[i]]$rotated[,1:2])
dim(A)
#224 2 Fri 1 Nov 2024
length(grep("_ref", rownames(A))) #78
length(grep("_hat", rownames(A))) #73
length(grep("_start", rownames(A))) #73

newnams<-gsub("_hat","",gsub("_ref","",gsub("_start","",rownames(A)) ) )

mysel_thresX=which(newnams %in% diff.vec[[heaString]][[ChoosenThreshold]])
rownames(A)[mysel_thresX]

#@
y=pcatoolsRes[[i]]$rotated[mysel_thresX,]
minmaxes=data.frame(c(min(y[,1]),min(y[,2]),max(y[,1]),max(y[,2])))
rownames(minmaxes)<-c("minPC1","minPC2","maxPC1","maxPC2")

#minmaxes<-data.frame(lapply( y,function(y) c(min(y[,1]),min(y[,2]),max(y[,1]),max(y[,2]))))
rownames(minmaxes)<-c("minPC1","minPC2","maxPC1","maxPC2")

mins=apply(as.data.frame(minmaxes[c(1,2),1]),1,min)
mins

maxes=apply(as.data.frame(minmaxes[c(3,4),]),1,max)
maxes
xlims<-c(mins[1],max(maxes[1],5))
ylims<-c(mins[2],max(maxes[1],5))
#@
plt<-mybiplotdebug( pcatoolsRes[[i]][mysel_thresX,],
                    mysel_thresX,#vector of indices
                    showLoadings = T,
                    labSize = 3.5,
                    pointSize = 3,
                    sizeLoadingsNames = 2.5,
                    lengthLoadingsArrowsFactor = 0.5,
                    ntopLoadings = 5,
                    max.overlaps = 100,
                    
                    lab = rownames(pcatoolsRes[[i]]$rotated),
                    selectLab=rownames(pcatoolsRes[[i]]$rotated)[mysel_thresX],#rownames(pcatoolsRes[[i]]$rotated)[ which(newnams %in% names(which(hclusgrp==cl_id)))],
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
                    ylim=ylims,#c(-5, 2.5),
                    xlim=xlims#c(-15, 0)
)


pcatoolsRes[[i]][[ChoosenThreshold]]<-plt

fileName=paste('pca_SWmat_reverseA_Fri1Nov24_ChoosenThreshold', ChoosenThreshold,'_',heaString,'.pdf',sep="")
pdf(fileName, width =20, height=26)
#return(list( hm.disj, )
plot(pcatoolsRes[[i]][[ChoosenThreshold]])
dev.off()

#### 3: generate clusters and visualize pca swmat biplot based on cluster memberships to restrict the size of input data and zooming into spatial patterns alias clusters)

###################################################################################################################
#@@@@@@  feed  CLUSTERING procedure (hclust) with previously generated TRAJECTORIES  (toplot_FIN) @@@####
### identify and store bestK, memberships and numerousness of each cluster ########################################
###################################################################################################################
library("clValid")

clValidTrajectories=list()
for (i in 1:32){
  
  heaString=paste('hea',i,sep="") 
  
  LastC=dim(toplot_FIN[[i]])[2]
  colnames(toplot_FIN[[i]])[LastC]<-"PC1.z";colnames(toplot_FIN[[i]])[LastC-1]<-"PC2.z"
  
  
  clValidTrajectories[[heaString]]<-list()
  clValidTrajectories[[heaString]][["bestK"]]<-list()
  clValidTrajectories[[heaString]][["memberships"]]<-list()
  clValidTrajectories[[heaString]][["num"]]<-list()
  
  reshclust<-hclust(dist(toplot_FIN[[i]]))
  resvalid<-clValid(as.matrix(toplot_FIN[[i]]), nClust=2:30, method="ward")
  
  bestK<-as.numeric(names(which.max(table(as.numeric(optimalScores(resvalid)[,3])))))
  clValidTrajectories[[heaString]][["bestK"]]<-bestK
  clValidTrajectories[[heaString]][["memberships"]]<-cutree(reshclust, k=bestK)
  #plot(as.dendrogram(reshclust)) #just plotting the dendrogram
  clValidTrajectories[[heaString]][["num"]]<-table(cutree(reshclust, k=bestK))
  
}

str(clValidTrajectories)
save(clValidTrajectories,file="clValidTrajectories_reverseA_Fri1Nov2024.rda")

clValidTrajectories[[heaString]]$num
#very unlucky example
#1   2 
#112   1 

#################à trying to zoom in indi 8
i=8
A<-as.matrix(pcatoolsRes[[i]]$rotated[,1:2])
dim(A)
#234 2
length(grep("_ref", rownames(A))) #90
length(grep("_hat", rownames(A))) #72
length(grep("_start", rownames(A))) #72

newnams<-gsub("_hat","",gsub("_ref","",gsub("_start","",rownames(A)) ) )

#clValidTrajectories[["hea8"]]$num
# 1  2  3  4  5  6  7  8  9 10 11 12 13 14 15 16 17 18 19 20 21 22 23 24 25 26 27 28 29 30 
#40 17  2 20  1  4  1  1  1  3  2  2  2  1  1  1  1  2  1  1  1  1  1  1  1  1  1  1  1  1 

cl_id_highestNum= names(sort(clValidTrajectories[["hea8"]]$num,decreasing = T))[1]
cl_id_secondHighestNum=names(sort(clValidTrajectories[["hea8"]]$num,decreasing = T))[2]
names( which(clValidTrajectories[["hea8"]]$memberships == cl_id_highestNum ))
# are there 40 names? yes there are 


mysel_clX=paste('mysel_',cl_id_secondHighestNum,sep="")
mysel_clX=which(newnams %in% names( which(clValidTrajectories[["hea8"]]$memberships == cl_id_secondHighestNum )))
rownames(A)[mysel_clX]# 17*3=57 BUT i SEE 60

cl_id_secondHighestNum
i

plt<-mybiplotdebug( pcatoolsRes[[i]],
                    mysel_clX,#vector of indices
                    showLoadings = T,
                    labSize = 3.5,
                    pointSize = 3,
                    sizeLoadingsNames = 2.5,
                    lengthLoadingsArrowsFactor = 0.5,
                    ntopLoadings = 5,
                    max.overlaps = 100,
                    
                    lab = rownames(pcatoolsRes[[i]]$rotated),
                    selectLab=rownames(pcatoolsRes[[i]]$rotated)[mysel_clX],#rownames(pcatoolsRes[[i]]$rotated)[ which(newnams %in% names(which(hclusgrp==cl_id)))],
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
                      ref_spcfc='violet')#,
                    
                    #colkey = c(hat = "darkolivegreen3", start = 'darkgreen',ref='lightgreen'),
                    #ylim=c(-5, 2.5),
                    #xlim=c(-15, 0)
)

clID=paste('cl',cl_id_secondHighestNum,sep = "")
clID
pcatoolsRes[[i]][[clID]]<-plt

heaString=paste('hea',i,sep="")

fileName=paste('pca_SWmat_reverseA_Fri1stOfNov24_', clID,'_',heaString,'.pdf',sep="")
pdf(fileName, width =20, height=26)
#return(list( hm.disj, )
plot(pcatoolsRes[[i]][[clID]])
dev.off()

#### 4: visualize heatmap of ori data weighted by loadings to find bacteria metabolite associations based on cluster memberships to restrict the size of input data and zooming into spatial patterns alias clusters)
#dim(toplot_FIN[[i]])# 

#View(toplot_FIN[[i]][names( which(clValidTrajectories[[heaString]]$memberships ==cl_id_secondHighestNum )), ])

thresh=2#0.05#0.1
ChoosenThreshold=as.character(thresh)
heaString
#Afin.list[[heaString]][["matrix"]]<-Afin
#### 1: heatmap of data structure Afin (rawdata weighted by pca loadings )...also create csv file and or hash data structure (using threshold based on change in relative abundance to restrict the size of input data)
rowlabels.TMP<-gsub("_hat","",gsub("_ref","",gsub("_start","",rownames(Afin.list[[heaString]][["matrix"]])) ) )
idx.thresEqual2=which(rowlabels.TMP %in% names( which(clValidTrajectories[[heaString]]$memberships ==cl_id_secondHighestNum )))
df<-Afin[idx.thresEqual2,]# it is already restricted to this compounds set: unique(as.vector(impbact))
dim(df)
#View(df)

threshold.noise=0.001
#df_filtered <- df[apply(df, 1, function(row) all(abs(row) >= threshold.noise)), ]
#dim(df_filtered)

# Step 1: Zero out values below the threshold (in absolute value)
df[df < threshold.noise & df > -threshold.noise] <- 0

# Step 2: Remove rows where all values are zero
df_filtered1 <- df[rowSums(df != 0) > 0, ]
dim(df_filtered1)

df_filtered2 <- df_filtered1[,colSums(df_filtered1) > 0 ]
dim(df_filtered2)

# Print the filtered data frame
str(df_filtered2)
colnames_df_filtered2.tmp<-colnames(df_filtered2)
load("./Data/CHEMnamsKEGGCMPDwithGlycansWithInv.rda")
load("./Data/NAMSandNAMSinv.updated.rda")
colnames(df_filtered2)<-CHEMnamsKEGGCMPD[colnames(df_filtered2)]
row2_labels<-gsub("_hat","",gsub("_ref","",gsub("_start","",rownames(df_filtered2)) ) )
newNAMS[row2_labels]
rownames(df_filtered2)<-paste(newNAMS[row2_labels],'_',rownames(df_filtered2),sep="")
colnames(df_filtered2)<-paste(colnames_df_filtered2.tmp,'_',colnames(df_filtered2),sep="")
#View(df_filtered2)
#both=rbind(df_filtered2,colnames(df_filtered1))
fname=paste(heaString,".csv",sep="")
write.table(df_filtered2,file=fname,row.names=T,col.names=T,sep='\t')

library(gplots)

fileName=paste('heatmap_SWmat_filtered_Fri1stNov24_',ChoosenThreshold,'_',heaString,'.pdf',sep="")
pdf(fileName, width =8, height=4)
heatmap.2(as.matrix(df_filtered2), col=colorRampPalette(c("blue","white","red"))(100), trace="none",Rowv = FALSE,dendrogram = "column", # Only column dendrogram
          cexRow = 0.45,          # Reduce the size of row labels
          cexCol = 0.45,
          srtCol = 45,           # Set column labels at 45-degree angle
          adjCol = c(1, 1),
          margins = c(10, 10),
          lhei=c(3,10), keysize=0.8, #key.par = list(cex=0.5),
          #keysize = 0.8,           # Reduce the size of the color key
          #lwid=c(1,9),
          key.par = list(cex = 0.5))
#mtext(side = 2, at = seq(from = 0.5, to = 3.5, length.out = length(row2_labels)),
#text =as.vector(newNAMS[row2_labels]), las = 1, cex = 0.8, adj = 1,line=-2)

dev.off()

#### 5: faceting

fileName=paste('pca_SWmat_reverseA_Fri1stNov24_', clID,'_',heaString,'.pdf',sep="")
pdf(fileName, width =20, height=26)
#return(list( hm.disj, )
plot(pcatoolsRes[[i]][[clID]])
dev.off()

# faceting with ggplot
LastC=dim(toplot_FIN[[i]])[2]
colnames(toplot_FIN[[i]])[LastC]<-"PC1.z";colnames(toplot_FIN[[i]])[LastC-1]<-"PC2.z"

df<-data.frame(id=rownames(toplot_FIN[[i]]),
               clIDS=as.vector(clValidTrajectories[[heaString]]$memberships),
               toplot_FIN[[i]])


# Reshape from wide to long, ensuring the id column is retained
df_long <- pivot_longer(
  df,
  cols = starts_with("PC"),  # Columns to reshape
  names_to = c(".value", "status"),  # Split column names into value and status
  names_pattern = "PC(\\d)\\.(.*)",  # Extract PC number and status
  values_drop_na = TRUE  # In case there are any missing values
)

df_long$status <- recode(df_long$status, x = "reference", y = "start", z = "hat")
# Ensure that the original `id` column is retained during the reshaping process


# Print the reshaped data
print(df_long)
# Load required libraries

fileName=paste('trajectories_SWmat_Fri1stNov24_allClusters_',heaString,'.pdf',sep="")

pdf(fileName, width =20, height=36)
# Plot the trajectories with arrows using geom_segment
ggplot(df_long, aes(x = `1`, y = `2`, color = status, group = id)) +
  geom_point(size = 3) +  # Plot points for each status
  # Add arrows between the statuses (start -> hat -> reference)
  geom_segment(aes(xend = lead(`1`), yend = lead(`2`)), 
               arrow = arrow(length = unit(0.3, "cm")),  # Add arrowhead
               show.legend = FALSE) +                   # Hide line legend
  theme_minimal() +                                     # Apply a minimal theme
  labs(title = "Item Trajectories with Arrows",
       x = "PC1",
       y = "PC2") +
  scale_color_manual(values = c("start" = "blue", "intermediate" = "orange", "reference" = "green", "hat" = "red")) +
  facet_wrap(~ clIDS, nrow = 15, ncol = 2,scales = "free") +  # Arrange facets in a grid with M rows and N columns
  theme(legend.position = "right")           # Position the legend to the right
dev.off()

