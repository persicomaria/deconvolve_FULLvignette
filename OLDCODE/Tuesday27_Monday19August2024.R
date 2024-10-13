setwd("~/deconvolve_github_persicomaria/FULL/);load("~/deconvolve_github_persicomaria/FULL/codechuncks/.RData")
setwd("~/deconvolve_github_persicomaria/FULL/")
load("~/deconvolve_github_persicomaria/FULL/codechuncks/.RData")
ls()
i
pcatoolsRes[[i]]
pcatoolsRes[[i]]$rotated
hclust(pcatoolsRes[[i]]$rotated)
hclust(pcatoolsRes[[i]]$rotated[,1:2])
as.matrix(pcatoolsRes[[i]]$rotated[,1:2])
dist(as.matrix(pcatoolsRes[[i]]$rotated[,1:2]))
hclust(dist(as.matrix(pcatoolsRes[[i]]$rotated[,1:2])))
reshclust<-hclust(dist(as.matrix(pcatoolsRes[[i]]$rotated[,1:2])))
reshclust
plot(hclust)
plot(hclust)
as.dendrogram(reshclust)
plot(as.dendrogram(reshclust))
cutree(as.dendrogram(reshclust), h=10)
cutree(reshclust, h=10)
table(cutree(reshclust, h=10))
table(cutree(reshclust, h=8))
table(cutree(reshclust, h=5))
table(cutree(reshclust, h=10))
table(cutree(reshclust, h=15))
table(cutree(reshclust, h=12))
table(cutree(reshclust, h=11))
which(cutree(reshclust, h=11)==4)
as.matrix(pcatoolsRes[[i]]$rotated[,1:2])
rownames(as.matrix(pcatoolsRes[[i]]$rotated[,1:2]))
A<-as.matrix(pcatoolsRes[[i]]$rotated[,1:2])
rbind(A[1:17,], A[18:34,])
reshclust<-hclust(dist(rbind(A[1:17,], A[18:34,])))
plot(as.dendrogram(reshclust))
A
reshclust<-hclust(dist(cbind(A[1:17,], A[18:34,])))
plot(as.dendrogram(reshclust))
table(cutree(reshclust, k=7))
table(cutree(reshclust, k=6))
hclusgrp<-cutree(reshclust, k=6)
hclusgrp==1
which(hclusgrp==1)
which(hclusgrp==1)+17
A
c(which(hclusgrp==1),which(hclusgrp==1)+17)
A[c(which(hclusgrp==1),which(hclusgrp==1)+17),]
plot(A[c(which(hclusgrp==1),which(hclusgrp==1)+17),])
text(A[c(which(hclusgrp==1),which(hclusgrp==1)+17),], labels=rownames(A[c(which(hclusgrp==1),which(hclusgrp==1)+17),]))
plot(A[c(which(hclusgrp==2),which(hclusgrp==2)+17),])
text(A[c(which(hclusgrp==2),which(hclusgrp==2)+17),], labels=rownames(A[c(which(hclusgrp==2),which(hclusgrp==2)+17),]))
plot(A[c(which(hclusgrp==3),which(hclusgrp==3)+17),])
text(A[c(which(hclusgrp==3),which(hclusgrp==3)+17),], labels=rownames(A[c(which(hclusgrp==3),which(hclusgrp==3)+17),]))
plot(A[c(which(hclusgrp%in%c(1,2,3)),which(hclusgrp%in%c(1,2,3))+17),])
sel<-c(which(hclusgrp==2),which(hclusgrp==2)+17)
plot(A[sel,], col=hclusgrp[sel])
sel=c(which(hclusgrp%in%c(1,2,3)),which(hclusgrp%in%c(1,2,3))+17)
plot(A[sel,], col=hclusgrp[sel])
plot(A[c(which(hclusgrp==1),which(hclusgrp==1)+17),], xlim=c(-30,10))
plot(A[sel,], col=rep(hclusgrp[sel],2))
hclusgrp
hclusgrp[sel]
hclusgrpfin<-c(hclusgrp, hclusgrp)
names(hclusgrpfin)<-rownames(A[sel,])
hclusgrpfin
hclusgrpfin<-c(hclusgrp, hclusgrp)
names(hclusgrpfin)<-rownames(A)
hclusgrpfin
plot(A[sel,], col=hclusgrp[sel])
hclusgrp[sel]
sel
length(hclusgrpfin)
plot(A[sel,], col=hclusgrpfin[sel])
plot(A[sel,], col=hclusgrpfin[sel], pch=19)
plot(A[c(which(hclusgrp==1),which(hclusgrp==1)+17),], pch=19, xlim=c(-30,10), ylim=c(-15,20))
plot(A[c(which(hclusgrp==1),which(hclusgrp==1)+17),], pch=19, xlim=c(-30,10), ylim=c(-15,20))
plot(A[sel,], col=hclusgrpfin[sel], pch=19, xlim=c(-30,10), ylim=c(-15,20)
)
plot(A[c(which(hclusgrp==1),which(hclusgrp==1)+17),], pch=19, xlim=c(-30,10), ylim=c(-15,20))
plot(A[c(which(hclusgrp==2),which(hclusgrp==2)+17),], col=2, pch=19, xlim=c(-30,10), ylim=c(-15,20))
plot(A[c(which(hclusgrp==3),which(hclusgrp==3)+17),], col=3, pch=19, xlim=c(-30,10), ylim=c(-15,20))
par(mfrow=c(2,2))
plot(A[sel,], col=hclusgrpfin[sel], pch=19, xlim=c(-30,10), ylim=c(-15,20))
plot(A[c(which(hclusgrp==1),which(hclusgrp==1)+17),], pch=19, xlim=c(-30,10), ylim=c(-15,20))
plot(A[c(which(hclusgrp==3),which(hclusgrp==3)+17),], col=3, pch=19, xlim=c(-30,10), ylim=c(-15,20))
plot(A[c(which(hclusgrp==2),which(hclusgrp==2)+17),], col=2, pch=19, xlim=c(-30,10), ylim=c(-15,20))
A[sel,]
A2<-cbind(A[1:17,], A[18:34,])
A2
A[sel,]
par(mfrow=c(3,2))
plot(A[sel,], col=hclusgrpfin[sel], pch=19, xlim=c(-30,10), ylim=c(-15,20))
plot(A[c(which(hclusgrp==1),which(hclusgrp==1)+17),], pch=19, xlim=c(-30,10), ylim=c(-15,20))
plot(A[c(which(hclusgrp==2),which(hclusgrp==2)+17),], col=2, pch=19, xlim=c(-30,10), ylim=c(-15,20))
plot(A[c(which(hclusgrp==3),which(hclusgrp==3)+17),], col=3, pch=19, xlim=c(-30,10), ylim=c(-15,20))
plot(A[c(which(hclusgrp==),which(hclusgrp==4)+17),], col=4, pch=19, xlim=c(-30,10), ylim=c(-15,20))
plot(A[c(which(hclusgrp==4),which(hclusgrp==4)+17),], col=4, pch=19, xlim=c(-30,1
0), ylim=c(-15,20))
plot(A[c(which(hclusgrp==4),which(hclusgrp==4)+17),], col=4, pch=19
)
plot(A[sel,], col=hclusgrpfin[sel], pch=19, xlim=c(-30,320), ylim=c(-15,20))
plot(A, col=hclusgrpfin, pch=19)
plot(A, col=hclusgrpfin, pch=19)
plot(A, col=hclusgrpfin, pch=19)
plot(A, col=hclusgrpfin, pch=19)
plot(A, col=hclusgrpfin, pch=19)
plot(A, col=hclusgrpfin, pch=19)
plot(A[c(which(hclusgrp==1),which(hclusgrp==1)+17),], pch=19
)
plot(A[c(which(hclusgrp==2),which(hclusgrp==2)+17),], pch=19)
i=3
plot(A[c(which(hclusgrp==i),which(hclusgrp==i)+17),], pch=19)
i=4;plot(A[c(which(hclusgrp==i),which(hclusgrp==i)+17),], col=i,pch=19)
i=5;plot(A[c(which(hclusgrp==i),which(hclusgrp==i)+17),], col=i,pch=19)
table(hclusgrpfin)
par(mfrow=c(3,3))
plot(A, col=hclusgrpfin, pch=19)
for (i in c(1:6)){plot(A[c(which(hclusgrp==i),which(hclusgrp==i)+17),], col=i,pch=19)}
plot(A, col=hclusgrpfin, pch=19)
plot(A, col=hclusgrpfin, pch=19)
plot(A, col=hclusgrpfin, pch=19)
for (i in c(1:6)){plot(A[c(which(hclusgrp==i),which(hclusgrp==i)+17),], col=i,pch=19); text(A[c(which(hclusgrp==i),which(hclusgrp==i)+17), labels=rownames(A[c(which(hclusgrp==i),which(hclusgrp==i)+17)), col=i)}
for (i in c(1:6)){plot(A[c(which(hclusgrp==i),which(hclusgrp==i)+17),], col=i,pch=19); text(A[c(which(hclusgrp==i),which(hclusgrp==i)+17),], labels=rownames(A[c(which(hclusgrp==i),which(hclusgrp==i)+17)), col=i)}
for (i in c(1:6)){plot(A[c(which(hclusgrp==i),which(hclusgrp==i)+17),], col=i,pch=19); text(A[c(which(hclusgrp==i),which(hclusgrp==i)+17),], labels=rownames(A[c(which(hclusgrp==i),which(hclusgrp==i)+17)),], col=i)}
for (i in c(1:6)){plot(A[c(which(hclusgrp==i),which(hclusgrp==i)+17),], col=i,pch=19); text(A[c(which(hclusgrp==i),which(hclusgrp==i)+17),], labels=rownames(A[c(which(hclusgrp==i),which(hclusgrp==i)+17)),]), col=i)}
for (i in c(1:6)){plot(A[c(which(hclusgrp==i),which(hclusgrp==i)+17),], col=i,pch=19); text(A[c(which(hclusgrp==i),which(hclusgrp==i)+17),], labels=rownames(A[c(which(hclusgrp==i),which(hclusgrp==i)+17),]), col=i)}
