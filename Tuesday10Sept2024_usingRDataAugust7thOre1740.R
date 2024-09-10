#setwd("C:\\Users\\user\\Desktop\\")

#load("August7th.RData")

setwd("C:\\Users\\user\\Desktop\\deconvolve_github_persicomaria\\FULL")
#load("C:\\Users\\user\\Desktop\\Deconvolve\\Data\\vecOfPercentFattyAcidCompl.FromKOsBYspeAllNorm.rda")
load("C:\\Users\\user\\Desktop\\deconvolve_github_persicomaria\\FULL\\August7th.RData")

#i is =32

dim(as.matrix(pcatoolsRes[[i]]$rotated[,1:2]))
# 34 2
head(as.matrix(pcatoolsRes[[i]]$rotated[,1:2]))
tail(as.matrix(pcatoolsRes[[i]]$rotated[,1:2]))
#            PC1        PC2
#428128 -20.6839519  -9.284880
#657317   0.4055958  15.884459
#536231 -27.0709366 -11.587292
#537011  -0.1306300  25.633769
#515620 -25.6231744 -10.413038
#445970 -24.5370056  -9.070348

as.matrix(dist(as.matrix(pcatoolsRes[[i]]$rotated[,1:2])))
#              471870_start 679935_start 592028_start 1123263_start 1278306_start 556264_start 537937_start
#471870_start      0.000000    22.584530     2.099891  3.767941e+01  3.767941e+01 3.767941e+01   25.8535650
#679935_start     22.584530     0.000000    20.514851  1.552837e+01  1.552837e+01 1.552837e+01    3.5946708
#592028_start      2.099891    20.514851     0.000000  3.558102e+01  3.558102e+01 3.558102e+01   23.7650682
#1123263_start    37.679409    15.528373    35.581024  0.000000e+00  7.961963e-14 8.819393e-14   11.9886643
#1278306_start    37.679409    15.528373    35.581024  7.961963e-14  0.000000e+00 1.065814e-14   11.9886643

reshclust<-hclust(dist(as.matrix(pcatoolsRes[[i]]$rotated[,1:2])))
reshclust
plot(as.dendrogram(reshclust))

cutree(reshclust, h=10)
table(cutree(reshclust, h=10))
table(cutree(reshclust, h=8))
table(cutree(reshclust, h=5))
table(cutree(reshclust, h=10))
table(cutree(reshclust, h=15))
table(cutree(reshclust, h=12))
table(cutree(reshclust, h=11))
which(cutree(reshclust, h=11)==4) # in cluster 4, we have six members

A<-as.matrix(pcatoolsRes[[i]]$rotated[,1:2])
rownames(A)[1:17]
rownames(A)[18:34]
#vediCbind=cbind(A[1:17,], A[18:34,])
#View(vediCbind)

reshclust<-hclust(dist(cbind(A[1:17,], A[18:34,])))
plot(as.dendrogram(reshclust))
table(cutree(reshclust, k=7))
table(cutree(reshclust, k=6))
#1 2 3 4 5 6 
#6 3 4 1 2 1 

### codechunck relevant info
#################################### HCLUST RESULTS ASSOCIATED TO CUTREE FUNCTION WITH NUM OF CLUSTERS = 6 ###############

hclusgrp<-cutree(reshclust, k=6)
# hclusgrp==1
#471870_start  679935_start  592028_start 1123263_start 1278306_start 
#TRUE         FALSE          TRUE         FALSE         FALSE 

which(hclusgrp==1)
which(hclusgrp==1)+17 #in this pcaTools result (corresponding to indi 32) we have 17 bacteria of type "start" and the same 17 
# of type "rebalanced"
#A

# which(hclusgrp==1)
#471870_start 592028_start 411479_start 428128_start 515620_start 445970_start 
#1            3            9           12           16           17 
# which(hclusgrp==1)+17
#471870_start 592028_start 411479_start 428128_start 515620_start 445970_start 
#18           20           26           29           33           34

#c(which(hclusgrp==1),which(hclusgrp==1)+17) the start microbes and the rebalanced ones


hclusgrp
# there are three members in cluster 2(so 3*2= 6 bacteria in the plot because there is type "start" and the type "rebal"), 4 members in cluster 3
#471870_start  679935_start  592028_start 1123263_start 1278306_start  556264_start  537937_start  411476_start  411479_start 
#1             2             1             3             3             3             2             2             1 
#367928_start  657322_start  428128_start  657317_start  536231_start  537011_start  515620_start  445970_start 
#3             4             1             5             6             5             1             1 


A[c(which(hclusgrp==1),which(hclusgrp==1)+17),]
plot(A[c(which(hclusgrp==1),which(hclusgrp==1)+17),], xlim=c(-30,10),ylim=c(-15,5))
text(A[c(which(hclusgrp==1),which(hclusgrp==1)+17),], labels=rownames(A[c(which(hclusgrp==1),which(hclusgrp==1)+17),]))

plot(A[c(which(hclusgrp==2),which(hclusgrp==2)+17),], xlim=c(-30,10),ylim=c(-15,5))
text(A[c(which(hclusgrp==2),which(hclusgrp==2)+17),], labels=rownames(A[c(which(hclusgrp==2),which(hclusgrp==2)+17),]))

plot(A[c(which(hclusgrp==3),which(hclusgrp==3)+17),], xlim=c(-40,5),ylim=c(-15,5))
text(A[c(which(hclusgrp==3),which(hclusgrp==3)+17),], labels=rownames(A[c(which(hclusgrp==3),which(hclusgrp==3)+17),]))

plot(A[c(which(hclusgrp%in%c(1,2,3)),which(hclusgrp%in%c(1,2,3))+17),], xlim=c(-40,15),ylim=c(-15,5))
plot(A[c(which(hclusgrp%in%c(4,5,6)),which(hclusgrp%in%c(4,5,6))+17),])
# to plot this you should set xlim and ylim in this way: , xlim=c(-40,315),ylim=c(-15,105)

#sel<-c(which(hclusgrp==2),which(hclusgrp==2)+17) 
#plot(A[sel,], col=hclusgrp[sel])

# let's focus on only the first three clusters
sel=c(which(hclusgrp%in%c(1,2,3)),which(hclusgrp%in%c(1,2,3))+17)
sel
hclusgrp[sel]
#hclusgrp[sel]
#471870_start  679935_start  592028_start 1123263_start 1278306_start  556264_start  537937_start  411476_start  411479_start 
#1             2             1             3             3             3             2             2             1 
#367928_start  428128_start  515620_start  445970_start          <NA>          <NA>          <NA>          <NA>          <NA> 
#  3             1             1             1            NA            NA            NA            NA            NA 
#<NA>          <NA>          <NA>          <NA>          <NA>          <NA>          <NA>          <NA> 
#  NA            NA            NA            NA            NA            NA            NA            NA 

plot(A[c(which(hclusgrp==1),which(hclusgrp==1)+17),], xlim=c(-40,15))

hclusgrpfin<-c(hclusgrp, hclusgrp)
names(hclusgrpfin)<-rownames(A)
hclusgrpfin
length(hclusgrpfin)

plot(A[sel,], col=hclusgrpfin[sel])
plot(A[sel,], col=hclusgrpfin[sel], pch=19)


plot(A[sel,], col=hclusgrpfin[sel], pch=19, xlim=c(-30,10), ylim=c(-15,20))

plot(A[c(which(hclusgrp==1),which(hclusgrp==1)+17),], col=1, pch=19)
plot(A[c(which(hclusgrp==2),which(hclusgrp==2)+17),], col=2, pch=19)
plot(A[c(which(hclusgrp==3),which(hclusgrp==3)+17),], col=3, pch=19)
par(mfrow=c(2,2))
#plot(A[sel,], col=hclusgrpfin[sel], pch=19, xlim=c(-30,10), ylim=c(-15,20))
plot(A[c(which(hclusgrp==1),which(hclusgrp==1)+17),],col=1, pch=19, xlim=c(-40,10), ylim=c(-15,20))
plot(A[c(which(hclusgrp==3),which(hclusgrp==3)+17),], col=3, pch=19, xlim=c(-40,10), ylim=c(-15,20))
plot(A[c(which(hclusgrp==2),which(hclusgrp==2)+17),], col=2, pch=19, xlim=c(-40,10), ylim=c(-15,20))
#A[sel,]


par(mfrow=c(3,2))
plot(A[sel,], col=hclusgrpfin[sel], pch=19, xlim=c(-30,10), ylim=c(-15,20))
plot(A[c(which(hclusgrp==1),which(hclusgrp==1)+17),], pch=19, xlim=c(-30,10), ylim=c(-15,20))
plot(A[c(which(hclusgrp==2),which(hclusgrp==2)+17),], col=2, pch=19, xlim=c(-30,10), ylim=c(-15,20))
plot(A[c(which(hclusgrp==3),which(hclusgrp==3)+17),], col=3, pch=19, xlim=c(-30,10), ylim=c(-15,20))

plot(A[c(which(hclusgrp==4),which(hclusgrp==4)+17),], col=4, pch=19) # xlim coordinate ~= 320 !!!

plot(A[sel,], col=hclusgrpfin[sel], pch=19, xlim=c(-30,320), ylim=c(-15,20))
plot(A, col=hclusgrpfin, pch=19)

plot(A[c(which(hclusgrp==1),which(hclusgrp==1)+17),], pch=19)
plot(A[c(which(hclusgrp==2),which(hclusgrp==2)+17),], pch=19)
j=3
plot(A[c(which(hclusgrp==j),which(hclusgrp==j)+17),], pch=19)
j=4;plot(A[c(which(hclusgrp==j),which(hclusgrp==j)+17),], col=j,pch=19)
j=5;plot(A[c(which(hclusgrp==j),which(hclusgrp==j)+17),], col=j,pch=19)
table(hclusgrpfin)

plot(A, col=hclusgrpfin, pch=19)
load("C:\\Users\\user\\Desktop\\deconvolve_github_persicomaria\\FULL\\.RData")
#load()
pdf(file="facetingTrajectories_Tue10Sept2024.pdf",width = 16, height = 28)
par(mfrow=c(3,3))

#for (j in c(1:6)){plot(A[c(which(hclusgrp==j),which(hclusgrp==j)+17),], col=i,pch=19)}

for (j in c(1:6)){plot(A[c(which(hclusgrp==j),which(hclusgrp==j)+17),], col=i,pch=19);
                  text(A[c(which(hclusgrp==j),which(hclusgrp==j)+17),], 
                  labels=rownames(A[c(which(hclusgrp==j),which(hclusgrp==j)+17),]))
  }

dev.off()


