m = matrix(1:6,2,3)
m
rownames(m)<-c("a","b")
colnames(m)<-c("aba","bub","kol")
m
library(reshape2)
melt(m)
a<-melt(m)
v1<-a$value
names(v1)<-paste0(a$Var1,"_",a$Var2)
v1

b<-a
b$value<-a$value+c(1,1,1,2,2,2)
b

v2<-b$value
names(v2)<-paste0(b$Var1,"_",b$Var2)
v1
v2

cbind(v1,v2)
hclust(dist(cbind(v1,v2)))
library(gplots2)
library(gplots)
heatmap.2(cbind(v1,v2), trace="none")
heatmap.2(cbind(v1,v2,v1+c(0,5,2,4,5,6)), trace="none")
heatmap.2(cbind(v1,v2,v1+c(0,5,2,4,5,6), v2+c(10,15,-2,8,3,0)), trace="none")
heatmap.2(cbind(v1,v2,v1+c(0,5,2,4,5,6), v2+c(10,15,-2,8,3,0)), trace="none", col=colorRampPalette(c("white","red","yellow"))(10))
heatmap.2(cbind(v1,v2,v1+c(0,5,2,4,5,6), v2+c(10,15,-2,8,3,0)), trace="none", col=colorRampPalette(c("white","yellow","red"))(10))
heatmap.2(cbind(v1,v2,v2=v1+c(0,5,2,4,5,6), v3v2+c(10,15,-2,8,3,0)), trace="none", col=colorRampPalette(c("white","yellow","red"))(10))
heatmap.2(cbind(v1,v2,v3=v1+c(0,5,2,4,5,6), v4=v2+c(10,15,-2,8,3,0)), trace="none", col=colorRampPalette(c("white","yellow","red"))(10))
