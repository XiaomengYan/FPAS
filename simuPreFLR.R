N = 5e4
R = 3
PhiSeq = rep(1,50)
Cseq = c(1e2,2e2,5e2,1e3,2e3,5e3,1e4)
lambdaSeq=100*(1:50)^(-2.5)
Rep = 500
nocore = 8

library(fda)
library(doParallel)
library(foreach)
library(parallel)
library(matrixcalc)
library(RSpectra)
source("randPreFLR.R")
args <- commandArgs(trailingOnly = TRUE)
Leverage.Type <- args[1] 

Err.List = list()
for (c in 1:length(Cseq)) {
  print(c)
  cl =  makeCluster(nocore)
  registerDoParallel(cl)
  Sub.SampleSize_ = Cseq[c]
  errdf <- foreach(n = 1:Rep, .combine = rbind) %dopar% {
    RegressionObj = randPreFLR$new(Sample.size = N, Eigen.value = lambdaSeq, 
                                Phi.coeff = PhiSeq ,
                                Dim.of.Subspace = R, Leverage.Type = Leverage.Type)
    #### Leverage Sample #######
    LeverageSample = RegressionObj$LeverageSample(Sub.Sample.size = Sub.SampleSize_)
    LeverageLSlist = RegressionObj$LSestimator(sX_ = LeverageSample$sX,sY_ = LeverageSample$sY)
    Lpred = RegressionObj$Pred.Error(LSlist = LeverageLSlist)
    Lest = RegressionObj$Est.Error(LSlist = LeverageLSlist) 
    
    ### Uniform Sample #######
    UniformSample = RegressionObj$UniformSample(Sub.Sample.size = Sub.SampleSize_)
    UniformLSlist = RegressionObj$LSestimator(sX_ = UniformSample$sX, sY_ = UniformSample$sY)
    Upred = RegressionObj$Pred.Error(LSlist = UniformLSlist)
    Uest = RegressionObj$Est.Error(LSlist = UniformLSlist)
    
    ### Weighted Sample ######
    WeightedSample = RegressionObj$WeightedSample(Sub.Sample.size = Sub.SampleSize_)
    WeightedLSlist = RegressionObj$LSestimator(sX_ = WeightedSample$sX,sY_ = WeightedSample$sY)
    Wpred = RegressionObj$Pred.Error(LSlist = WeightedLSlist)
    West = RegressionObj$Est.Error(LSlist = WeightedLSlist)
    
    ### Precision Sample
    PrecisionSample = RegressionObj$PrecisionSample(Sub.Sample.size = Sub.SampleSize_)
    PrecisionLSlist = RegressionObj$LSestimator(sX_ = PrecisionSample$sX,sY_ = PrecisionSample$sY)
    Ppred = RegressionObj$Pred.Error(LSlist = PrecisionLSlist)
    Pest = RegressionObj$Est.Error(LSlist = PrecisionLSlist)
    
    return(data.frame(Ppred,Pest, Lpred,Lest,Wpred,West,Upred,Uest))
  }
  stopCluster(cl)
  Err.List[[c]] = errdf
}

save(Err.List, file = paste0("../data_more/FLR_",Leverage.Type,".RData"))
