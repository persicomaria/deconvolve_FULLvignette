load("/run/user/1000/gvfs/smb-share:server=ces-hsm.cerit-sc.cz,share=export/home/40822/000020-Shares/999990-rcxag/Projects/1_Internal/1_MethodDevelopment/deconvolve_FULLvignette-main/DataRR/cmpd2wilcoxon.list.rda")

res_padjusted<-p.adjust(unlist(lapply(cmpd2wilcoxon.list, function(x) x$wlcxnT$p.value)), method="BH")
sort(res_padjusted)

a<-names(which(sort(res_padjusted<0.05)))

i=5
boxplot(cmpd2wilcoxon.list[[a[i]]]$dataLongFormat$prmtScores~cmpd2wilcoxon.list[[a[i]]]$dataLongFormat$Traj)

cmpds<-cmpd2wilcoxon.list[[a[i]]]$dataLongFormat$prmtScores
trajectory<-cmpd2wilcoxon.list[[a[i]]]$dataLongFormat$Traj
trajectory_num<-cmpd2wilcoxon.list[[a[i]]]$dataLongFormat$Traj_num

library(ggwithinstats)
ggwithinstats(data=cmpd2wilcoxon.list[[a[i]]]$dataLongFormat, x=Traj, y=prmtScores, type="nonparametric")