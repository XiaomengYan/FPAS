## Parameter Initialization
lambdaSeq=100*(1:50)^(-2.5)
N = 5e4
Cseq = c(1e2,2e2,5e2,1e3,2e3,5e3,1e4)
Rep = 100
nocore = 8
args <- commandArgs(trailingOnly = TRUE)
Leverage.Type <- args[1] # U, MU, MN, N
R = as.numeric(args[2])

library(fda)
library(doParallel)
library(foreach)
library(parallel)
library(matrixcalc)
library(RSpectra)
source("randPreData.R")


GenerateRandFun = function(N,Leverage.Type = Leverage.Type,
                           EigenValue = lambdaSeq, 
                           nTXX = nTXX){
  t_seq = seq(from = 0, to = 1, length.out = nTXX)
  Ns = length(lambdaSeq)
  fmat =  fourier(t_seq, nbasis =  Ns + 1)
  fmat = fmat[,-1]
  if(Leverage.Type == "U"){
    Z = matrix(rnorm(Ns*N,mean = 0,sd = 1),N, Ns)
  }
  if(Leverage.Type == "MU7"){
    Z = matrix(rt(n = Ns*N, df = 7), N, Ns)
  }
  if(Leverage.Type == "MU5"){
    Z = matrix(rt(n = Ns*N, df = 5), N, Ns)
  }
  if(Leverage.Type == "MU3"){
    Z = matrix(rt(n = Ns*N, df = 3), N, Ns)
  }
  if(Leverage.Type == "MN"){
    Z = matrix(rlaplace(n = Ns*N), N, Ns)
  }
  if(Leverage.Type == "VN"){
    Z = matrix(rt(n = Ns*N, df = 1), N, Ns)
  }
  if(Leverage.Type == "Outlier"){
    label = sample(c(0,1), size = N, replace = TRUE ,prob = c(0.2,0.8))
    outlier_size = sum(label == 0)
    normal_size = sum(label == 1)
    Z = matrix(0, N,Ns)
    Z[which(label == 0),] = rmvnorm(n = outlier_size, mean = rep(1,Ns), sigma = diag(1,Ns))
    Z[which(label ==1 ),] = rmvnorm(n = normal_size, mean = rep(0,Ns), sigma = diag(1,Ns))
  }
  Z = sweep(Z, 2, sqrt(EigenValue), "*")
  X = Z%*%t(fmat)
  return(X)
}

rlaplace = function(n,mu = 0,sigma = 1){
  U = runif(n,-1/2,1/2)
  y = mu - sigma*sign(U)*log(1-2*abs(U))  
  return(y)
}


fev_est = function(sX, nTXX, R, N){
  # sX: C by nTXX subsampled functional observations
  sX.TensorMat = crossprod(sX)   
  sX.C = sX.TensorMat/N
  sX.pca =  eigen(sX.C,symmetric = TRUE,only.values = TRUE)
  sX.lambda = sX.pca$values
  FVEres = sum(sX.lambda[1:R])/sum(sX.lambda)
  return(FVEres)
}

################################################
## Code: Full data generation 
###############################################
library(fda)
library(mvtnorm)
nTXX = 1e3
set.seed(42)
X = GenerateRandFun(N,Leverage.Type = Leverage.Type,
                    EigenValue = lambdaSeq,nTXX = nTXX)
X.TensorMat = crossprod(X)
X.C =  X.TensorMat/N
X.pca = eigen(X.C,symmetric = TRUE)
X.lambda = X.pca$values/nTXX
X.fmat = X.pca$vectors*sqrt(nTXX)
# full sample variance explained. 
hfev = sum(X.lambda[1:R])/sum(X.lambda)
print("Full Sample Calculation Finished!")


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
  EntireSample = randPreData$new(X_ = X, X.C_ = X.C,
                                     X.lambda_ = X.lambda[1:R],
                                     X.fmat_ = X.fmat[,1:R], R_ = R)
  ###### Uniform ####################
  sX_UNIF = EntireSample$UniformSample(Sub.Sample.size = Sub.SampleSize_)
  Ufev = fev_est(sX = sX_UNIF,nTXX = nTXX,R = R,N = N )
  ###### Weighted #################
  # =================xx====================
  sX_IMPO = EntireSample$WeightedSample(Sub.Sample.size =  Sub.SampleSize_)
  Wfev = fev_est(sX = sX_IMPO,nTXX = nTXX,R = R,N = N)
  ###### FunprinSS #####################
  # ================= xx =========================
  sX_FunprinSS = EntireSample$LeverageSample(Sub.Sample.size = Sub.SampleSize_)
  Lfev = fev_est(sX = sX_FunprinSS, nTXX = nTXX,R = R,N = N )
  ############# FPAS ##########################
  sX_FPAS = EntireSample$PrecisionSample(Sub.Sample.size = Sub.SampleSize_)
  Pfev = fev_est(sX = sX_FPAS,nTXX = nTXX,R = R,N = N )
  return(data.frame("Full_FV" = hfev,"UNIF_FV" = Ufev,"IMPO_FV" = Wfev,"FPSS_FV" = Lfev,"FPAS_FV" = Pfev))
  }
  stopCluster(cl)
  Err.List[[i]] = errdf
  }
save(Err.List, file = paste0("../data/R_",as.character(R),"_", Leverage.Type,".RData"))





