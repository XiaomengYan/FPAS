library(R6)
randPreDataFLR <- R6Class(
  "randPreDataFLR", 
  portable = FALSE, 
  public = list(
    N = NA, ## All sample size
    C = NA, ## subsample size
    Ns = NA,  ## True dimension of eigen space
    R = NA,   ## The dimension of principal subspace
    EigenValue = numeric(0), ## True eigen values of length Ns
    
    t_seq = numeric(0), ## random function are evaluated at t_seq
    nTXX = numeric(0), ## the length of t_seq
    X = numeric(0), ## generated random function matrix (N x nTXX)
    PHI = numeric(0), ## coefficient function (nTXX x 1)
    Y = numeric(0),  ## Response vector (N x 1)
    hatY = numeric(0), ## prediction 
    hatPHI = numeric(0), ## full sample estimation Phi
    
    X.C = numeric(0),  ## Full sample covariance operator
    X.lambda = numeric(0), ## eigen-value of X.C
    X.fmat = numeric(0),  ## eigen functions of X.C
    Zscore = numeric(0),
    
    initialize = function(X = X_,X.C = X.C_,X.lambda = X.lambda_, X.fmat = X.fmat_,
                          R = R_,Y = Y_,hatPHI = hatPHI_, hatY = hatY_){
      require(RSpectra)
      require(mvtnorm)
      require(fda)
      require(matrixcalc)
      X <<- X
      X.C <<- X.C
      X.lambda <<- X.lambda
      X.fmat <<- X.fmat
      nTXX <<- dim(X)[2]
      N <<- dim(X)[1]
      R <<- R
      Y <<- Y
      hatY <<- hatY
      hatPHI <<- hatPHI
    },
    
    UniformSample = function(Sub.Sample.size){
      C <<- Sub.Sample.size
      uniIndex = sample(1:N, size = C, replace = TRUE)
      uniResMat = X[uniIndex,]
      uniResRes = Y[uniIndex]
      return(list("sX" = uniResMat/sqrt(C*1/N),"sY" = uniResRes/sqrt(C*1/N)))
    }, 
    
    
    WeightedSample = function(Sub.Sample.size, alpha = 1){
      C <<- Sub.Sample.size
      normVec = rowSums(X^2)
      weightVec = normVec/sum(normVec)*alpha + (1-alpha)*1/N
      weightIndex = sample(x = 1:N,size = C, replace = TRUE, prob = weightVec)
      weightResMat = X[weightIndex,] / sqrt( C * weightVec[weightIndex] )
      weightResRes = Y[weightIndex]/ sqrt( C * weightVec[weightIndex] )
      return(list("sX" = weightResMat,"sY" = weightResRes))
    }, 
    
    LeverageSample = function(Sub.Sample.size){
      sXp = self$WeightedSample(Sub.Sample.size = Sub.Sample.size, alpha = 0.5)
      PilotList = self$Compute.subSample.Cov(sXp$sX)
      sX.C = PilotList$sX.C
      sX.pca = PilotList$sX.pca
      sX.lambda = PilotList$sX.lambda
      sX.fmat = PilotList$sX.fmat
      
      psi_np = X %*% sX.fmat/nTXX
      x_residual = X - tcrossprod(psi_np,sX.fmat)
      psi_np = sweep(psi_np, 2, sqrt(sX.lambda), "/")
      Pvec = rowSums(psi_np^2) + rowSums(x_residual^2) / (nTXX * sX.lambda[R])
      
      weightVec = Pvec/sum(Pvec)            ## Normalization
      LeverageIndex = sample(1:N,size = C,replace = TRUE,prob = weightVec)
      LeverageResMat = X[LeverageIndex,] / sqrt( C* weightVec[LeverageIndex] )
      LeverageResRes = Y[LeverageIndex] / sqrt( C* weightVec[LeverageIndex] )
      return(list("sX" = LeverageResMat,"sY" = LeverageResRes))
    },
    
    PrecisionSample = function(Sub.Sample.size){
      C <<- Sub.Sample.size
      sXp = self$WeightedSample(Sub.Sample.size = Sub.Sample.size, alpha = 0.5)
      PilotList = self$Compute.subSample.Cov(sXp$sX)
      sX.C = PilotList$sX.C
      sX.pca = PilotList$sX.pca
      sX.lambda = PilotList$sX.lambda
      sX.fmat = PilotList$sX.fmat
      
      psi_np = X %*% sX.fmat/nTXX
      x_residual = X - tcrossprod(psi_np,sX.fmat)
      psi_np = sweep(psi_np, 2, sX.lambda, "/")
      Pvec = rowSums(psi_np^2) + rowSums(x_residual^2) / (nTXX * sX.lambda[R]^2)
      
      weightVec = Pvec/sum(Pvec)            ## Normalization
      LeverageIndex = sample(1:N,size = C,replace = TRUE,prob = weightVec)
      LeverageResMat = X[LeverageIndex,] / sqrt( C* weightVec[LeverageIndex] )
      LeverageResRes = Y[LeverageIndex] / sqrt( C* weightVec[LeverageIndex] )
      return(list("sX" = LeverageResMat,"sY" = LeverageResRes))
    },
    
    Compute.subSample.Cov = function(sX_){
      sX.TensorMat = crossprod(sX_)   
      sX.C = sX.TensorMat/N
        sX.pca = eigen(sX.C,symmetric = TRUE)
        sX.lambda = sX.pca$values[1:R]/nTXX
        sX.fmat = sX.pca$vectors[,1:R]*sqrt(nTXX)
      return(list("sX.C" = sX.C, "sX.pca" = sX.pca, "sX.lambda" = sX.lambda, "sX.fmat" = sX.fmat))
    },
    
    LSestimator = function(sX_,sY_){
      hatZ = 1/N*crossprod(sX_,sY_)
      sX.TensorMat = crossprod(sX_)
      sX.C = sX.TensorMat/N
      sX.pca = eigen(sX.C,symmetric = TRUE)
      sX.lambda = sX.pca$values[1:R]/nTXX
      sX.fmat = sX.pca$vectors[,1:R]*sqrt(nTXX)
      invsX.C = tcrossprod(sweep(sX.fmat, MARGIN = 2, sX.lambda, "/"),sX.fmat)
      tildePHI = invsX.C%*%hatZ / nTXX
      tildeY = X%*%tildePHI/nTXX
      return(list("tildePHI"=tildePHI,"tildeY" = tildeY))
    },
    
    ## Two comparison metrics
    Pred.Error = function(LSlist){
      tildeY = LSlist[[2]]
      return(sum((hatY - tildeY)^2)/N)
    }, 
    
    Est.Error = function(LSlist){
      tildePHI = LSlist[[1]]
      err = norm(hatPHI-tildePHI, type = "2")/sqrt(nTXX)
      return(err)
    }
    
    
  ), ## public list
  private = list(
    rlaplace = function(n,mu = 0,sigma = 1){
      U = runif(n,-1/2,1/2)
      y = mu - sigma*sign(U)*log(1-2*abs(U))  
      return(y)
    }
  )
)