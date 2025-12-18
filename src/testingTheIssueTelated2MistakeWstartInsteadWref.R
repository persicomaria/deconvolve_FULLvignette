setwd("~/deconvolve_github_persicomaria/FULL/codechuncks/")
load("wStart_Smat.RData")
source("./src/deconvoluteMAIN.v8.R")
library(nnls)
#install.packages("nnls")
library(SimDesign)
#install.packages("SimDesign")

wStart<-wStart*100
head(wStart)
max(wStart)

wRef<-wStart
dRef<-Smatrix.cleaned%*%wRef


deconvolution_result <- deconvoluteMAIN(
  Smat = Smatrix.cleaned,
  dRef = dRef,
  wRef = wStart,
  wStart = wStart,
  ompCall = FALSE, 
  maxit = 200
)
