sel<-which(abs(pcatoolsRes[i][[1]]$rotated[,1])>20)
selNam<-rownames(pcatoolsRes[i][[1]]$rotated[which(abs(pcatoolsRes[i][[1]]$rotated[,1])>20),])


plot(sort(pcatoolsRes[i][[1]]$rotated[sel,1]), type="h", col=colkey[(pcatoolsRes[i][[1]]$metadata$subgroups[sel])][order(pcatoolsRes[i][[1]]$rotated[sel,1])])

plot(sort(pcatoolsRes[i][[1]]$rotated[,1]), type="h", col=colkey[(pcatoolsRes[i][[1]]$metadata$subgroups)][order(pcatoolsRes[i][[1]]$rotated[,1])])
