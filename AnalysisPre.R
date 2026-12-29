GenerateDF = function(Err.List, Cseq, R = 8){
  n = length(Cseq)
  Rep = dim(Err.List[[1]])[1]
  ## Precision Subsampling
  P.hs = rep(0,n)
  P.hs.sd = rep(0,n)
  P.op = rep(0,n)
  P.op.sd = rep(0,n)
  P.sub.hs = rep(0,n)
  P.sub.hs.sd = rep(0,n)
  P.sub.op = rep(0,n)
  P.sub.op.sd = rep(0,n)
  Pinv.hs = rep(0,n)
  Pinv.hs.sd = rep(0,n)
  Pinv.op = rep(0,n)
  Pinv.op.sd = rep(0,n)
  P.eigen = matrix(0,nrow = n, ncol = R)
  P.eigen.sd = matrix(0,nrow = n, ncol = R)
  
  ## Importance Subsampling
  W.hs = rep(0,n)
  W.hs.sd = rep(0,n)
  W.op = rep(0,n)
  W.op.sd = rep(0,n)
  W.sub.hs = rep(0,n)
  W.sub.hs.sd = rep(0,n)
  W.sub.op = rep(0,n)
  W.sub.op.sd = rep(0,n)
  Winv.hs = rep(0,n)
  Winv.hs.sd = rep(0,n)
  Winv.op = rep(0,n)
  Winv.op.sd = rep(0,n)
  W.eigen = matrix(0,nrow = n, ncol = R)
  W.eigen.sd = matrix(0,nrow = n, ncol = R)
  
  # FunprinSS
  L.hs = rep(0,n)
  L.hs.sd = rep(0,n)
  L.op = rep(0,n)
  L.op.sd = rep(0,n)
  L.sub.hs = rep(0,n)
  L.sub.hs.sd = rep(0,n)
  L.sub.op = rep(0,n)
  L.sub.op.sd = rep(0,n)
  Linv.hs = rep(0,n)
  Linv.hs.sd = rep(0,n)
  Linv.op = rep(0,n)
  Linv.op.sd = rep(0,n)
  L.eigen = matrix(0,nrow = n, ncol = R)
  L.eigen.sd = matrix(0,nrow = n, ncol = R)
  
  ## Uniform Subsampling
  U.hs = rep(0,n)
  U.hs.sd = rep(0,n)
  U.op = rep(0,n)
  U.op.sd = rep(0,n)
  U.sub.hs = rep(0,n)
  U.sub.hs.sd = rep(0,n)
  U.sub.op = rep(0,n)
  U.sub.op.sd = rep(0,n)
  Uinv.hs = rep(0,n)
  Uinv.hs.sd = rep(0,n)
  Uinv.op = rep(0,n)
  Uinv.op.sd = rep(0,n)
  U.eigen = matrix(0,nrow = n, ncol = R)
  U.eigen.sd = matrix(0,nrow = n, ncol = R)
  
  for (i in 1:n) {
    Errdf <- Err.List[[i]]
    
    L.hs[i] <- median(Errdf[,1])
    L.hs.sd[i] <- mad(Errdf[,1])/sqrt(Rep)/0.68
    L.op[i] <- median(Errdf[,2])
    L.op.sd[i] <- mad(Errdf[,2])/sqrt(Rep)/0.68
    L.sub.hs[i] <- median(Errdf[,3])
    L.sub.hs.sd[i] <- mad(Errdf[,3])/sqrt(Rep)/0.68
    L.sub.op[i] <- median(Errdf[,4])
    L.sub.op.sd[i] <- mad(Errdf[,4])/sqrt(Rep)/0.68
    Linv.hs[i] = median(Errdf[,5])
    Linv.hs.sd[i] = mad(Errdf[,5])/sqrt(Rep)/0.68
    Linv.op[i] = median(Errdf[,6])
    Linv.op.sd[i] = mad(Errdf[,6])/sqrt(Rep)/0.68
    L.eigen[i,] <- as.vector(apply(Errdf[,7:(6+R)],MARGIN = 2,median))
    L.eigen.sd[i,]<- as.vector(apply(Errdf[,7:(6+R)],MARGIN = 2,mad)/sqrt(Rep)/0.68)
    
    W.hs[i] <- median(Errdf[,7+R])
    W.hs.sd[i] <- mad(Errdf[,7+R])/sqrt(Rep)/0.68
    W.op[i] <- median(Errdf[,8+R])
    W.op.sd[i] <- mad(Errdf[,8+R])/sqrt(Rep)/0.68
    W.sub.hs[i] <- median(Errdf[,9+R])
    W.sub.hs.sd[i] <- mad(Errdf[,9+R])/sqrt(Rep)/0.68
    W.sub.op[i] <- median(Errdf[,10+R])
    W.sub.op.sd[i] <- mad(Errdf[,10+R])/sqrt(Rep)/0.68
    Winv.hs[i] = median(Errdf[,11+R])
    Winv.hs.sd[i] = mad(Errdf[,11+R])/sqrt(Rep)/0.68
    Winv.op[i] = median(Errdf[,12+R])
    Winv.op.sd[i] = mad(Errdf[,12+R])/sqrt(Rep)/0.68
    W.eigen[i,] <- as.vector(apply(Errdf[,(13+R):(12+2*R)],MARGIN = 2,median))
    W.eigen.sd[i,]<- as.vector(apply(Errdf[,(13+R):(12+2*R)],MARGIN = 2,mad)/sqrt(Rep)/0.68)
    
    U.hs[i] <- median(Errdf[,(13+2*R)])
    U.hs.sd[i] <- mad(Errdf[,(13+2*R)])/sqrt(Rep)/0.68
    U.op[i] <- median(Errdf[,(14+2*R)])
    U.op.sd[i] <- mad(Errdf[,(14+2*R)])/sqrt(Rep)/0.68
    U.sub.hs[i] <- median(Errdf[,(15+2*R)])
    U.sub.hs.sd[i] <- mad(Errdf[,(15+2*R)])/sqrt(Rep)/0.68
    U.sub.op[i] <- median(Errdf[,(16+2*R)])
    U.sub.op.sd[i] <- mad(Errdf[,(16+2*R)])/sqrt(Rep)/0.68
    Uinv.hs[i] = median(Errdf[,(17+2*R)])
    Uinv.hs.sd[i] = mad(Errdf[,(17+2*R)])/sqrt(Rep)/0.68
    Uinv.op[i] = median(Errdf[,(18+2*R)])
    Uinv.op.sd[i] = mad(Errdf[,(18+2*R)])/sqrt(Rep)/0.68
    U.eigen[i,] <- as.vector(apply(Errdf[,(19+2*R):(18+3*R)],MARGIN = 2,median))
    U.eigen.sd[i,]<- as.vector(apply(Errdf[,(19+2*R):(18+3*R)],MARGIN = 2,mad)/sqrt(Rep)/0.68)
    
    P.hs[i] <- median(Errdf[,(19+3*R)])
    P.hs.sd[i] <- mad(Errdf[,(19+3*R)])/sqrt(Rep)/0.68
    P.op[i] <- median(Errdf[,(20+3*R)])
    P.op.sd[i] <- mad(Errdf[,(20+3*R)])/sqrt(Rep)/0.68
    P.sub.hs[i] <- median(Errdf[,(21+3*R)])
    P.sub.hs.sd[i] <- mad(Errdf[,(21+3*R)])/sqrt(Rep)/0.68
    P.sub.op[i] <- median(Errdf[,(22+3*R)])
    P.sub.op.sd[i] <- mad(Errdf[,(22+3*R)])/sqrt(Rep)/0.68
    Pinv.hs[i] = median(Errdf[,(23+3*R)])
    Pinv.hs.sd[i] = mad(Errdf[,(23+3*R)])/sqrt(Rep)/0.68
    Pinv.op[i] = median(Errdf[,(24+3*R)])
    Pinv.op.sd[i] = mad(Errdf[,(24+3*R)])/sqrt(Rep)/0.68
    P.eigen[i,] <- as.vector(apply(Errdf[,(25+3*R):(24+4*R)],MARGIN = 2,median))
    P.eigen.sd[i,]<- as.vector(apply(Errdf[,(25+3*R):(24+4*R)],MARGIN = 2,mad)/sqrt(Rep)/0.68)
  }
  GAdf <- data.frame(Cseq,
                     L.hs,L.hs.sd,L.op,L.op.sd, 
                     L.sub.hs, L.sub.hs.sd,L.sub.op, L.sub.op.sd, 
                     Linv.hs,Linv.hs.sd,Linv.op,Linv.op.sd, 
                     L.eigen, L.eigen.sd, 
                     W.hs,W.hs.sd,W.op,W.op.sd, 
                     W.sub.hs, W.sub.hs.sd,W.sub.op, W.sub.op.sd, 
                     Winv.hs,Winv.hs.sd,Winv.op,Winv.op.sd, 
                     W.eigen, W.eigen.sd, 
                     U.hs,U.hs.sd,U.op,U.op.sd, 
                     U.sub.hs, U.sub.hs.sd,U.sub.op, U.sub.op.sd, 
                     Uinv.hs,Uinv.hs.sd,Uinv.op,Uinv.op.sd,
                     U.eigen, U.eigen.sd, 
                     P.hs, P.hs.sd,P.op,P.op.sd, 
                     P.sub.hs, P.sub.hs.sd,P.sub.op, P.sub.op.sd, 
                     Pinv.hs,Pinv.hs.sd,Pinv.op,Pinv.op.sd,
                     P.eigen, P.eigen.sd)
  temp <- c(".hs",".hs.sd",".op",".op.sd",".sub.hs",".sub.hs.sd",".sub.op",
            ".sub.op.sd","inv.hs","inv.hs.sd","inv.op","inv.op.sd", paste0(".eigen",1:R),
            paste0(".eigen",1:R,".sd"))
  colnames(GAdf) <- c("Cseq",paste0("L",temp),paste0("W",temp),paste0("U",temp),paste0("P",temp))
  return(GAdf)
}

GenerateDF_mean = function(Err.List, Cseq, R = 8){
  n = length(Cseq)
  Rep = dim(Err.List[[1]])[1]
  ## Precision Subsampling
  P.hs = rep(0,n)
  P.hs.sd = rep(0,n)
  P.op = rep(0,n)
  P.op.sd = rep(0,n)
  P.sub.hs = rep(0,n)
  P.sub.hs.sd = rep(0,n)
  P.sub.op = rep(0,n)
  P.sub.op.sd = rep(0,n)
  Pinv.hs = rep(0,n)
  Pinv.hs.sd = rep(0,n)
  Pinv.op = rep(0,n)
  Pinv.op.sd = rep(0,n)
  P.eigen = matrix(0,nrow = n, ncol = R)
  P.eigen.sd = matrix(0,nrow = n, ncol = R)
  
  ## Importance Subsampling
  W.hs = rep(0,n)
  W.hs.sd = rep(0,n)
  W.op = rep(0,n)
  W.op.sd = rep(0,n)
  W.sub.hs = rep(0,n)
  W.sub.hs.sd = rep(0,n)
  W.sub.op = rep(0,n)
  W.sub.op.sd = rep(0,n)
  Winv.hs = rep(0,n)
  Winv.hs.sd = rep(0,n)
  Winv.op = rep(0,n)
  Winv.op.sd = rep(0,n)
  W.eigen = matrix(0,nrow = n, ncol = R)
  W.eigen.sd = matrix(0,nrow = n, ncol = R)
  
  # FunprinSS
  L.hs = rep(0,n)
  L.hs.sd = rep(0,n)
  L.op = rep(0,n)
  L.op.sd = rep(0,n)
  L.sub.hs = rep(0,n)
  L.sub.hs.sd = rep(0,n)
  L.sub.op = rep(0,n)
  L.sub.op.sd = rep(0,n)
  Linv.hs = rep(0,n)
  Linv.hs.sd = rep(0,n)
  Linv.op = rep(0,n)
  Linv.op.sd = rep(0,n)
  L.eigen = matrix(0,nrow = n, ncol = R)
  L.eigen.sd = matrix(0,nrow = n, ncol = R)
  
  ## Uniform Subsampling
  U.hs = rep(0,n)
  U.hs.sd = rep(0,n)
  U.op = rep(0,n)
  U.op.sd = rep(0,n)
  U.sub.hs = rep(0,n)
  U.sub.hs.sd = rep(0,n)
  U.sub.op = rep(0,n)
  U.sub.op.sd = rep(0,n)
  Uinv.hs = rep(0,n)
  Uinv.hs.sd = rep(0,n)
  Uinv.op = rep(0,n)
  Uinv.op.sd = rep(0,n)
  U.eigen = matrix(0,nrow = n, ncol = R)
  U.eigen.sd = matrix(0,nrow = n, ncol = R)
  
  for (i in 1:n) {
    Errdf <- Err.List[[i]]
    
    L.hs[i] <- mean(Errdf[,1])
    L.hs.sd[i] <- sd(Errdf[,1])/sqrt(Rep)
    L.op[i] <- mean(Errdf[,2])
    L.op.sd[i] <- sd(Errdf[,2])/sqrt(Rep)
    L.sub.hs[i] <- mean(Errdf[,3])
    L.sub.hs.sd[i] <- sd(Errdf[,3])/sqrt(Rep)
    L.sub.op[i] <- mean(Errdf[,4])
    L.sub.op.sd[i] <- sd(Errdf[,4])/sqrt(Rep)
    Linv.hs[i] = mean(Errdf[,5])
    Linv.hs.sd[i] = sd(Errdf[,5])/sqrt(Rep)
    Linv.op[i] = mean(Errdf[,6])
    Linv.op.sd[i] = sd(Errdf[,6])/sqrt(Rep)
    L.eigen[i,] <- as.vector(apply(Errdf[,7:(6+R)],MARGIN = 2,mean))
    L.eigen.sd[i,]<- as.vector(apply(Errdf[,7:(6+R)],MARGIN = 2,sd)/sqrt(Rep))
    
    W.hs[i] <- mean(Errdf[,7+R])
    W.hs.sd[i] <- sd(Errdf[,7+R])/sqrt(Rep)
    W.op[i] <- mean(Errdf[,8+R])
    W.op.sd[i] <- sd(Errdf[,8+R])/sqrt(Rep)
    W.sub.hs[i] <- mean(Errdf[,9+R])
    W.sub.hs.sd[i] <- sd(Errdf[,9+R])/sqrt(Rep)
    W.sub.op[i] <- mean(Errdf[,10+R])
    W.sub.op.sd[i] <- sd(Errdf[,10+R])/sqrt(Rep)
    Winv.hs[i] = mean(Errdf[,11+R])
    Winv.hs.sd[i] = sd(Errdf[,11+R])/sqrt(Rep)
    Winv.op[i] = mean(Errdf[,12+R])
    Winv.op.sd[i] = sd(Errdf[,12+R])/sqrt(Rep)
    W.eigen[i,] <- as.vector(apply(Errdf[,(13+R):(12+2*R)],MARGIN = 2,mean))
    W.eigen.sd[i,]<- as.vector(apply(Errdf[,(13+R):(12+2*R)],MARGIN = 2,sd)/sqrt(Rep))
    
    U.hs[i] <- mean(Errdf[,(13+2*R)])
    U.hs.sd[i] <- sd(Errdf[,(13+2*R)])/sqrt(Rep)
    U.op[i] <- mean(Errdf[,(14+2*R)])
    U.op.sd[i] <- sd(Errdf[,(14+2*R)])/sqrt(Rep)
    U.sub.hs[i] <- mean(Errdf[,(15+2*R)])
    U.sub.hs.sd[i] <- sd(Errdf[,(15+2*R)])/sqrt(Rep)
    U.sub.op[i] <- mean(Errdf[,(16+2*R)])
    U.sub.op.sd[i] <- sd(Errdf[,(16+2*R)])/sqrt(Rep)
    Uinv.hs[i] = mean(Errdf[,(17+2*R)])
    Uinv.hs.sd[i] = sd(Errdf[,(17+2*R)])/sqrt(Rep)
    Uinv.op[i] = mean(Errdf[,(18+2*R)])
    Uinv.op.sd[i] = sd(Errdf[,(18+2*R)])/sqrt(Rep)
    U.eigen[i,] <- as.vector(apply(Errdf[,(19+2*R):(18+3*R)],MARGIN = 2,mean))
    U.eigen.sd[i,]<- as.vector(apply(Errdf[,(19+2*R):(18+3*R)],MARGIN = 2,sd)/sqrt(Rep))
    
    P.hs[i] <- mean(Errdf[,(19+3*R)])
    P.hs.sd[i] <- sd(Errdf[,(19+3*R)])/sqrt(Rep)
    P.op[i] <- mean(Errdf[,(20+3*R)])
    P.op.sd[i] <- sd(Errdf[,(20+3*R)])/sqrt(Rep)
    P.sub.hs[i] <- mean(Errdf[,(21+3*R)])
    P.sub.hs.sd[i] <- sd(Errdf[,(21+3*R)])/sqrt(Rep)
    P.sub.op[i] <- mean(Errdf[,(22+3*R)])
    P.sub.op.sd[i] <- sd(Errdf[,(22+3*R)])/sqrt(Rep)
    Pinv.hs[i] = mean(Errdf[,(23+3*R)])
    Pinv.hs.sd[i] = sd(Errdf[,(23+3*R)])/sqrt(Rep)
    Pinv.op[i] = mean(Errdf[,(24+3*R)])
    Pinv.op.sd[i] = sd(Errdf[,(24+3*R)])/sqrt(Rep)
    P.eigen[i,] <- as.vector(apply(Errdf[,(25+3*R):(24+4*R)],MARGIN = 2,mean))
    P.eigen.sd[i,]<- as.vector(apply(Errdf[,(25+3*R):(24+4*R)],MARGIN = 2,sd)/sqrt(Rep))
  }
  GAdf <- data.frame(Cseq,
                     L.hs,L.hs.sd,L.op,L.op.sd, 
                     L.sub.hs, L.sub.hs.sd,L.sub.op, L.sub.op.sd, 
                     Linv.hs,Linv.hs.sd,Linv.op,Linv.op.sd, 
                     L.eigen, L.eigen.sd, 
                     W.hs,W.hs.sd,W.op,W.op.sd, 
                     W.sub.hs, W.sub.hs.sd,W.sub.op, W.sub.op.sd, 
                     Winv.hs,Winv.hs.sd,Winv.op,Winv.op.sd, 
                     W.eigen, W.eigen.sd, 
                     U.hs,U.hs.sd,U.op,U.op.sd, 
                     U.sub.hs, U.sub.hs.sd,U.sub.op, U.sub.op.sd, 
                     Uinv.hs,Uinv.hs.sd,Uinv.op,Uinv.op.sd,
                     U.eigen, U.eigen.sd, 
                     P.hs, P.hs.sd,P.op,P.op.sd, 
                     P.sub.hs, P.sub.hs.sd,P.sub.op, P.sub.op.sd, 
                     Pinv.hs,Pinv.hs.sd,Pinv.op,Pinv.op.sd,
                     P.eigen, P.eigen.sd)
  temp <- c(".hs",".hs.sd",".op",".op.sd",".sub.hs",".sub.hs.sd",".sub.op",
            ".sub.op.sd","inv.hs","inv.hs.sd","inv.op","inv.op.sd", paste0(".eigen",1:R),
            paste0(".eigen",1:R,".sd"))
  colnames(GAdf) <- c("Cseq",paste0("L",temp),paste0("W",temp),paste0("U",temp),paste0("P",temp))
  return(GAdf)
}


PlotErr = function(GAdf){
  library(latex2exp)
  err.typevec = c("inv.hs","inv.op",".sub.hs",".sub.op",".hs",".op",
                  ".eigen1",".eigen2",".eigen3",".eigen5")
  title.vec = c( '$||\\tilde{\\textbf{C}}^{+}_{XX}-\\widehat{\\textbf{C}}^{+}_{XX}||_{HS}$',
                 '$||\\tilde{\\textbf{C}}^{+}_{XX}-\\widehat{\\textbf{C}}^{+}_{XX}||$',
                 '$||\\tilde{\\textbf{P}}_{R}-\\widehat{\\textbf{P}}_{R}||_{HS}$',
                 '$||\\tilde{\\textbf{P}}_{R}-\\widehat{\\textbf{P}}_{R}||$',
    '$||\\tilde{\\textbf{C}}_{XX}-\\widehat{\\textbf{C}}_{XX}||_{HS}$',
                '$||\\tilde{\\textbf{C}}_{XX}-\\widehat{\\textbf{C}}_{XX}||$',
                '$||\\tilde{\\phi}_1-\\widehat{\\phi}_1||$',
                '$||\\tilde{\\phi}_2-\\widehat{\\phi}_2||$',
                '$||\\tilde{\\phi}_3-\\widehat{\\phi}_3||$')
  
  m <- matrix(c(1:10), nrow = 2, ncol = 5, byrow = TRUE)
  layout(mat = m, heights = c(0.5,0.5))
  ## legend
  for (i in 1:9){
    err.type = err.typevec[i]
    varname = paste0(c("P","L","W","U"), err.type)
    varname.sd = paste0(c("P","L","W","U"), err.type,".sd")
    par(mar = c(2.1,2,0.5,0.6))
    plot(GAdf$Cseq,GAdf[,varname[1]], "l",lty = 1, 
         lwd = 1.2,xlab = "",
         ylim = c(min(GAdf[,varname]),max(GAdf[,varname])),
         ylab = "",axes = FALSE,log = "y")
    grid(4,4,lwd = 0.4, lty = 2, col = "lightgrey")
    box(which = "plot", bty = "l")
    axis(side = 1,labels = TRUE,tcl = -0.3)
    axis(side = 2,labels = TRUE,tcl = -0.3)
    
    mtext(TeX(title.vec[i]),line = -4,adj = 0.85,cex = 0.9)
    points(GAdf$Cseq,GAdf[,varname[1]], pch = 16,cex = 1.2)
    arrows(GAdf$Cseq,GAdf[,varname[1]] - GAdf[,varname.sd[1]], 
           GAdf$Cseq,GAdf[,varname[1]] + GAdf[,varname.sd[1]], 
           length = 0.01,angle = 90, code = 3, col = "grey")
    
    lines(GAdf$Cseq,GAdf[,varname[2]], lty = 2, lwd = 1.2, col = "red")
    points(GAdf$Cseq,GAdf[,varname[2]], pch = 17,col = "red",cex = 1.2)
    arrows(GAdf$Cseq,GAdf[,varname[2]] - GAdf[,varname.sd[2]] , 
           GAdf$Cseq,GAdf[,varname[2]] + GAdf[,varname.sd[2]], 
           length = 0.01,angle = 90, code = 3, col = "grey")
    
    lines(GAdf$Cseq,GAdf[,varname[3]], lty = 4, lwd = 1.2, col = "blue")
    points(GAdf$Cseq,GAdf[,varname[3]], pch = 15,col = "blue",cex = 1.2)
    arrows(GAdf$Cseq,GAdf[,varname[3]] - GAdf[,varname.sd[3]], 
           GAdf$Cseq,GAdf[,varname[3]] + GAdf[,varname.sd[3]], 
           length = 0.01,angle = 90, code = 3, col = "grey")
    
    lines(GAdf$Cseq,GAdf[,varname[4]], lty = 5, lwd = 1.2, col = "green")
    points(GAdf$Cseq,GAdf[,varname[4]], pch = 18,col = "green",cex = 1.2)
    arrows(GAdf$Cseq,GAdf[,varname[4]] - GAdf[,varname.sd[3]], 
           GAdf$Cseq,GAdf[,varname[4]] + GAdf[,varname.sd[3]], 
           length = 0.01,angle = 90, code = 3, col = "grey")
  }
  #par(oma = c(0, 0, 0, 0), mar = c(0, 0, 0.05, 0))
  plot(1, type = "n", axes=FALSE, xlab="", ylab="")
  legend("left",legend = c("UNIF","IMPO","FunPrinSS","FPAS"),
         col = c("green","blue","red","black"),pch = c(18,15,17,16),
         lty = c(5,2,6,1), lwd = c(1.2,1.2,1.2,1.2),xpd = TRUE,bty = 'n',seg.len=5,
         text.font = 1.5, pt.cex = 1.5, text.width = 0.1, cex = 1.2,y.intersp = 1.2)
  
}

# print table

reshapedf = function(errdf0){
  errdf0 = round(errdf0,digits = 3 )
  err.typevec = c("inv.hs","inv.op",".sub.hs",".sub.op",".hs",".op",
                  ".eigen1",".eigen3")
  resdf = as.data.frame(matrix(nrow = 16, ncol = 0))
  for (i in 1:3) {
    resdf_tmp = data.frame("FPAS","FunprinSS","IMPO","UNIF")
    errdf_tmp = errdf0[i,]
    for(j in 1:8){
      err.type = err.typevec[j]
      varname = paste0(c("P","L","W","U"), err.type)
      varname.sd = paste0(c("P","L","W","U"), err.type,".sd")
      resdf_tmp[2*j-1,] = errdf_tmp[,varname]
      resdf_tmp[2*j,] = errdf_tmp[,varname.sd]
    }
    resdf = cbind(resdf, resdf_tmp)
  }
  return(resdf)
}


# data_new is polynomial decay with (-2.5) as power
#library(Cairo)
load("../data/data_more/Err_U.RData")
errdf = GenerateDF_mean(Err.List, Cseq = c(1e2,2e2,5e2,1e3,2e3,5e3,1e4),R = 3)
res_U = reshapedf(errdf0 = errdf[c(2,5,7),])
library(xtable)
xtable(res_U )

load("../data/data_more/Err_MN.RData")
errdf = GenerateDF_mean(Err.List, Cseq = c(1e2,2e2,5e2,1e3,2e3,5e3,1e4),R = 3)
res_MN = reshapedf(errdf0 = errdf[c(2,5,6),])
library(xtable)
xtable(res_MN)

load("../data/data_more/Err_MU3.RData")
errdf = GenerateDF_mean(Err.List, Cseq = c(1e2,2e2,5e2,1e3,2e3,5e3,1e4),R = 3)
res_MU3 = reshapedf(errdf0 = errdf[c(2,4,6),])
library(xtable)
xtable(res_MU3)



load("../data/data_more/Err_Outlier.RData")
errdf = GenerateDF_mean(Err.List, Cseq = c(1e2,2e2,5e2,1e3,2e3,5e3,1e4),R = 3)
res_Outlier = reshapedf(errdf0 = errdf[c(2,5,6),])
library(xtable)
xtable(res_Outlier)




##########################################
#plot
# data_new is polynomial decay with (-2) as power
load("../data/data_more/Err_U.RData")
errdf = GenerateDF_mean(Err.List, Cseq = c(1e2,2e2,5e2,1e3,2e3,5e3,1e4),R = 3)
pdf("../figs/U.pdf",height = 5, width = 10)
PlotErr(errdf[3:7,])
dev.off()

load("../data/data_more/Err_MN.RData")
errdf = GenerateDF_mean(Err.List, Cseq = c(1e2,2e2,5e2,1e3,2e3,5e3,1e4),R = 3)
pdf("../figs/MN.pdf",height = 5, width = 10)
PlotErr(errdf[3:7,])
dev.off()

load("../data/data_more/Err_MU3.RData")
errdf = GenerateDF_mean(Err.List, Cseq = c(1e2,2e2,5e2,1e3,2e3,5e3,1e4),R = 3)
pdf("../figs/MU3.pdf",height = 5, width = 10)
PlotErr(errdf[3:7,])
dev.off()


load("../data/data_more/Err_Outlier.RData")
errdf = GenerateDF_mean(Err.List, Cseq = c(1e2,2e2,5e2,1e3,2e3,5e3,1e4),R = 3)
pdf("../figs/Outlier.pdf",height = 5, width = 10)
PlotErr(errdf[3:7,])
dev.off()






# load("../data_new/power2_5/data_new/Err_MN.RData")
# errdf = GenerateDF(Err.List, Cseq = c(1e2,2e2,5e2,1e3,2e3,5e3,1e4),R = 3)
# PlotErr(errdf)

# cairo_pdf("../figs/power2/U.pdf",height = 3.8, width = 10)
# PlotErr(errdf)
# dev.off()
# 
# 
# load("../data_new/Err_MN.RData")
# errdf = GenerateDF(Err.List, Cseq = c(1e2,2e2,5e2,1e3,2e3,5e3,1e4),R = 5)
# errdf0 = errdf[1:6,]
# cairo_pdf("../figs/power2/MN.pdf",height = 3.8, width = 10)
# PlotErr(10*errdf0))
# dev.off()
# 
# 
# load("../data_new/Err_MU3.RData")
# errdf = GenerateDF(Err.List, Cseq = c(1e2,2e2,5e2,1e3,2e3,5e3,1e4),R = 5)
# errdf0 = errdf[1:6,]
# cairo_pdf("../figs/power2/MU3.pdf",height = 3.8, width = 10)
# PlotErr(errdf0)
# dev.off()
# 
# 
# load("../data_new/Err_Outlier.RData")
# errdf = GenerateDF(Err.List, Cseq = c(1e2,2e2,5e2,1e3,2e3,5e3,1e4),R = 5)
# errdf0 = errdf[1:6,]
# cairo_pdf("../figs/power2/Outlier.pdf",height = 3.8, width = 10)
# PlotErr(errdf0)
# dev.off()
# 
# 
# 
# 
# 
# 
# load("../data/data/Err_MN.RData")
# errdf = GenerateDF(Err.List, Cseq = c(1e2,2e2,5e2,1e3,2e3,5e3,1e4),R = 10)
# pdf("../figs/MN.pdf",width = 12, height = 8)
# PlotErr(errdf)
# dev.off()
# 
# load("../data/data/Err_U.RData")
# errdf = GenerateDF(Err.List, Cseq = c(1e2,2e2,5e2,1e3,2e3,5e3,1e4),R = 10)
# pdf("../figs/U.pdf",width = 12, height = 8)
# PlotErr(errdf)
# dev.off()
# 
# load("../data/data/Err_MU3.RData")
# errdf = GenerateDF(Err.List, Cseq = c(1e2,2e2,5e2,1e3,2e3,5e3,1e4),R = 10)
# pdf("../figs/MU3.pdf",width = 12, height = 8)
# PlotErr(errdf)
# dev.off()
# 
# load("../data/data/Err_Outlier.RData")
# errdf = GenerateDF(Err.List, Cseq = c(1e2,2e2,5e2,1e3,2e3,5e3,1e4),R = 10)
# pdf("../figs/Outlier.pdf",width = 12, height = 8)
# PlotErr(errdf)
# dev.off()

