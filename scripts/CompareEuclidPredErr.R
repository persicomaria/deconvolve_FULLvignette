load("Dokumenty/pred_err_matrix_RevB_Smat_18Sept2025notRescaled.rda")
load("Dokumenty/myDvec.rda")

corrplot::corrplot(t(pred_err_matrix[1:22,23:54]), is.corr=FALSE)

corrplot::corrplot(pred_err_matrix, is.corr=FALSE)

df_mat<-as.matrix(df)
eucl_df<-dist(t(df_mat))
eucl_df_mat<-as.matrix(eucl_df)

canberra_df<-dist(t(df_mat), method="canberra")
canberra_df_mat<-as.matrix(canberra_df)

hclust_res<-hclust(eucl_df, method = "ward.D2")
plot(hclust_res)

hclust_res_canberra<-hclust(canberra_df, method = "ward.D2")
plot(hclust_res_canberra)


pred_err_matrix_noNA<-pred_err_matrix
pred_err_matrix_noNA[which(is.na(pred_err_matrix))]<-0

corrplot::corrplot(pred_err_matrix_noNA, is.corr=FALSE,  order="hclust")

pred_err_mat_sel<-t(pred_err_matrix[23:54,1:22])
eucl_df_mat_sel<-eucl_df_mat[rownames(pred_err_mat_sel),colnames(pred_err_mat_sel)]
canberra_df_mat_sel<-canberra_df_mat[rownames(pred_err_mat_sel),colnames(pred_err_mat_sel)]

for (i in colnames(pred_err_mat_sel))
{
  plot(x=eucl_df_mat_sel[,i],y=pred_err_mat_sel[,i],type="n", main=i, ylab="Prediction Error", xlab="Euclidean distance")
  text(x=eucl_df_mat_sel[,i],y=pred_err_mat_sel[,i], labels=rownames(eucl_df_mat_sel))
  minnam<-names(which.min(pred_err_mat_sel[,i]))
  text(x=eucl_df_mat_sel[minnam,i],y=pred_err_mat_sel[minnam,i], labels=minnam, col=2)
  abline(v=eucl_df_mat_sel[minnam,i])
  abline(h=pred_err_mat_sel[minnam,i])
}

for (i in colnames(pred_err_mat_sel))
{
  plot(x=canberra_df_mat_sel[,i],y=pred_err_mat_sel[,i],type="n", main=i, ylab="Prediction Error", xlab="Canberra distance")
  text(x=canberra_df_mat_sel[,i],y=pred_err_mat_sel[,i], labels=rownames(eucl_df_mat_sel))
  minnam<-names(which.min(pred_err_mat_sel[,i]))
  text(x=canberra_df_mat_sel[minnam,i],y=pred_err_mat_sel[minnam,i], labels=minnam, col=2)
  abline(v=canberra_df_mat_sel[minnam,i])
  abline(h=pred_err_mat_sel[minnam,i])
}
