#N = 1e5
Cseq = c(1e2,2e2,5e2,1e3,2e3,5e3,1e4)
## Exponential Decay
#lambdaSeq = 2^(50:1)
## Polynomial Decay
lambdaSeq1=100*(1:50)^(-2.5)/100
N = 5e4
Cseq = c(1e2,2e2,5e2,1e3,2e3,5e3,1e4)
Rep = 100
nocore = 8
R = 3
library(fda)
library(doParallel)
library(foreach)
library(parallel)
library(matrixcalc)
library(RSpectra)
source("randPre.R")

args <- commandArgs(trailingOnly = TRUE)
Leverage.Type <- args[1] # U, MU, MN, N

Err.List = list()
for (i in 1:length(Cseq)) {
  Sub.SampleSize_ = Cseq[i]
  print(i)
  cl =  makeCluster(nocore)
  registerDoParallel(cl)
  errdf <- foreach(n = 1:Rep, .combine = rbind) %dopar% {
    library(fda)
    library(matrixcalc)
    library(RSpectra)
    EntireSample = randPre$new(Sample.size = N, Eigen.value = lambdaSeq,R = R ,Leverage.Type = Leverage.Type)
    ###### Uniform ####################
    sX = EntireSample$UniformSample(Sub.Sample.size = Sub.SampleSize_)
    #===== xx ====================
    UniformList = EntireSample$Compute.subSample.Cov(sX_ = sX)
    Uhs <- EntireSample$HS.loss(UniformList)
    Uop <- EntireSample$Operator.loss(UniformList)
    Usubhs <- EntireSample$HS.loss.subspace(UniformList)
    Usubop <- EntireSample$Operator.loss.subspace(UniformList)
    Uinvhs <- EntireSample$HS.loss.inverse(UniformList)
    Uinvop <- EntireSample$Operator.loss.inverse(UniformList)
    Upind <- EntireSample$Individual.eigen.loss(UniformList)
    ###### Weighted #################
    # =================xx====================
    sX = EntireSample$WeightedSample(Sub.Sample.size =  Sub.SampleSize_)
    WeightedList = EntireSample$Compute.subSample.Cov(sX_ = sX)
    Whs <- EntireSample$HS.loss(WeightedList)
    Wop <- EntireSample$Operator.loss(WeightedList)
    Wsubhs <- EntireSample$HS.loss.subspace(WeightedList)
    Wsubop <- EntireSample$Operator.loss.subspace(WeightedList)
    Winvhs <- EntireSample$HS.loss.inverse(WeightedList)
    Winvop <- EntireSample$Operator.loss.inverse(WeightedList)
    Wpind <- EntireSample$Individual.eigen.loss(WeightedList)
    ###### FunprinSS #####################
    # ================= xx =========================
    sX = EntireSample$LeverageSample(Sub.Sample.size = Sub.SampleSize_)
    LeverageList = EntireSample$Compute.subSample.Cov(sX = sX)
    Lhs <- EntireSample$HS.loss(LeverageList)
    Lop <- EntireSample$Operator.loss(LeverageList)
    Lsubhs <- EntireSample$HS.loss.subspace(LeverageList)
    Lsubop <- EntireSample$Operator.loss.subspace(LeverageList)
    Linvhs <- EntireSample$HS.loss.inverse(LeverageList)
    Linvop <- EntireSample$Operator.loss.inverse(LeverageList)
    Lpind <- EntireSample$Individual.eigen.loss(LeverageList)
    ############# FPAS ##########################
    sX = EntireSample$PrecisionSample(Sub.Sample.size = Sub.SampleSize_)
    PreList = EntireSample$Compute.subSample.Cov(sX = sX)
    Phs <- EntireSample$HS.loss(PreList)
    Pop <- EntireSample$Operator.loss(PreList)
    Psubhs <- EntireSample$HS.loss.subspace(PreList)
    Psubop <- EntireSample$Operator.loss.subspace(PreList)
    Pinvhs <- EntireSample$HS.loss.inverse(PreList)
    Pinvop <- EntireSample$Operator.loss.inverse(PreList)
    Ppind <- EntireSample$Individual.eigen.loss(PreList)
    return(data.frame(Lhs,Lop,Lsubhs, Lsubop, Linvhs, Linvop, t(Lpind[1:R]),
                      Whs,Wop,Wsubhs, Wsubop, Winvhs, Winvop,t(Wpind[1:R]), 
                      Uhs,Uop,Usubhs, Usubop, Uinvhs, Uinvop,t(Upind[1:R]),
                      Phs,Pop,Psubhs, Psubop, Pinvhs, Pinvop,t(Ppind[1:R])))
  }
  stopCluster(cl)
  Err.List[[i]] = errdf
}
save(Err.List, file = paste0("../data/Err_",Leverage.Type,".RData"))
