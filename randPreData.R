library(R6)
randPreData <- R6Class(
  "randPreData", 
  portable = FALSE,
  public = list(
    N = NA, ## All sample size (N)
    C = NA, ## subsample size
    R = NA,
    nTXX = numeric(0), ## the length of t_seq
    
    X = numeric(0), ## generated random function matrix (N x nTXX)
    X.C = numeric(0),  ## Full sample covariance operator
    X.lambda = numeric(0), ## eigen-value of X.C
    X.fmat = numeric(0),  ## eigen functions of X.C
    Poisson.prob = numeric(0),
    
    initialize = function(X_, X.C_, X.lambda_, X.fmat_, R_){
      require(RSpectra)
      require(mvtnorm)
      require(fda)
      require(matrixcalc)
      X <<- X_
      X.C <<- X.C_
      X.lambda <<- X.lambda_
      X.fmat <<- X.fmat_
      nTXX <<- dim(X)[2]
      N <<- dim(X)[1]
      R <<- R_
    },
    
    UniformSample = function(Sub.Sample.size){
      C <<- Sub.Sample.size
      uniIndex = sample(1:N, size = C, replace = TRUE)
      uniResMat = X[uniIndex,]
      return(uniResMat/sqrt(C*1/N))
    }, 
    
    WeightedSample = function(Sub.Sample.size, alpha = 1){
      C <<- Sub.Sample.size
      normVec = rowSums(X^2)
      weightVec = normVec/sum(normVec)*alpha + (1-alpha)*1/N
      weightIndex = sample(x = 1:N,size = C, replace = TRUE, prob = weightVec)
      weightResMat = X[weightIndex,] / sqrt( C * weightVec[weightIndex] )
      return(weightResMat)
    },
    
    
    LeverageSample = function(Sub.Sample.size){
      C <<- Sub.Sample.size
      sXp = self$WeightedSample(Sub.Sample.size = Sub.Sample.size, alpha = 0.5)
      PilotList = self$Compute.subSample.Cov(sXp)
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
      return(LeverageResMat)
    },
    
    PrecisionSample = function(Sub.Sample.size){
      C <<- Sub.Sample.size
      sXp = self$WeightedSample(Sub.Sample.size = Sub.Sample.size, alpha = 0.5)
      PilotList = self$Compute.subSample.Cov(sXp)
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
      return(LeverageResMat)
    },
    
    Compute.subSample.Cov = function(sX_){
      sX.TensorMat = crossprod(sX_)   
      sX.C = sX.TensorMat/N
      sX.pca =  eigs_sym(sX.C, k = R, which = "LM")
      sX.lambda = sX.pca$values/nTXX
      sX.fmat = sX.pca$vectors*sqrt(nTXX)
      return(list("sX.C" = sX.C, "sX.pca" = sX.pca, "sX.lambda" = sX.lambda, "sX.fmat" = sX.fmat))
    }, 
    
    HS.loss = function(Covlist){
      sX.C = Covlist$sX.C
      return(hilbert.schmidt.norm(X.C-sX.C)/nTXX)
    },
    
    # \|\hC_xx - \tC_xx\|
    Operator.loss = function(Covlist){
      sX.C = Covlist$sX.C
      lambdaSeq_max = eigs_sym(A = X.C-sX.C,k = 1,opts = list(retvec = FALSE))$values
      lambdaSeq_min = eigs_sym(A = X.C-sX.C,k = 1,sigma = 0,opts = list(retvec = FALSE))$values
      return(max(abs(c(lambdaSeq_max,lambdaSeq_min)))/nTXX)
    }, 
    
    
    HS.loss.subspace = function(Covlist){
      sX.fmat = Covlist$sX.fmat
      ResMat =  tcrossprod(X.fmat) - tcrossprod(sX.fmat)
      return(hilbert.schmidt.norm(ResMat)/nTXX)
    },
    
    # \|\hP_R - \tP_R\|
    Operator.loss.subspace = function(Covlist){
      sX.fmat = Covlist$sX.fmat
      ResMat =  tcrossprod(X.fmat) - tcrossprod(sX.fmat)
      lambdaSeq = eigen(ResMat,symmetric = TRUE,only.values = TRUE)[[1]]
      return(max(abs(lambdaSeq))/nTXX)
    }, 
    
    HS.loss.inverse = function(Covlist){
      sX.fmat = Covlist$sX.fmat
      sX.lambda = Covlist$sX.lambda
      X.fmat.norm = sweep(X.fmat,2,sqrt(X.lambda),"/")
      sX.fmat.norm = sweep(sX.fmat,2,sqrt(sX.lambda),"/")
      ResMat = tcrossprod(X.fmat.norm) -  tcrossprod(sX.fmat.norm)
      return(hilbert.schmidt.norm(ResMat)/nTXX)
    },
    
    # \|\hC_xx - \tC_xx\|
    Operator.loss.inverse = function(Covlist){
      sX.fmat = Covlist$sX.fmat
      sX.lambda = Covlist$sX.lambda
      X.fmat.norm = sweep(X.fmat,2,sqrt(X.lambda),"/")
      sX.fmat.norm = sweep(sX.fmat,2,sqrt(sX.lambda),"/")
      ResMat = tcrossprod(X.fmat.norm) -  tcrossprod(sX.fmat.norm)
      lambdaSeq_max = eigs_sym(A = ResMat,k = 1,opts = list(retvec = FALSE))$values
      lambdaSeq_min = eigs_sym(A = ResMat,k = 1,sigma = 0,opts = list(retvec = FALSE))$values
      return(max(abs(c(lambdaSeq_max,lambdaSeq_min)))/nTXX)
    
    }, 
    
    Individual.eigen.loss = function(Covlist){
      sX.fmat = Covlist$sX.fmat
      resVec = rep(0,R)
      for (ns in 1:R) {
        resVec[ns] = norm(X.fmat[,ns]-sign(as.numeric(t(X.fmat[,ns])%*%sX.fmat[,ns]))*sX.fmat[,ns],type = "2")
      }
      return(resVec/sqrt(nTXX))
    }
    
  ),
  private =  list(
    ## Function to calculate full sample covariance operator X.C and eigen-decomposition of X.C
    kDeter = function(s,h_order){
      flag = (C-s)*h_order[N-s] < sum(h_order[1:(N-s)])
      return(flag)
    }
  )
)


