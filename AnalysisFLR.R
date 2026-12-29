# Analysis FLR
#### Analysis FLR ###

GenerateDF = function(Err.List, Cseq){
  n = length(Cseq)
  Rep = dim(Err.List[[1]])[1]
  
  Ppred = rep(0,n)
  Ppred.sd = rep(0,n)
  Pest = rep(0,n)
  Pest.sd = rep(0,n)
  
  Lpred = rep(0,n)
  Lpred.sd = rep(0,n)
  Lest = rep(0,n)
  Lest.sd = rep(0,n)
  
  Wpred = rep(0,n)
  Wpred.sd = rep(0,n)
  West = rep(0,n)
  West.sd = rep(0,n)
  
  Upred = rep(0,n)
  Upred.sd = rep(0,n)
  Uest = rep(0,n)
  Uest.sd = rep(0,n)
  
  for (i in 1:n) {
    Errdf <- log(Err.List[[i]])
    Ppred[i] <- median(Errdf[,1])
    Ppred.sd[i] <- mad(Errdf[,1])/sqrt(Rep)/0.68
    Pest[i] <- median(Errdf[,2])
    Pest.sd[i] <- mad(Errdf[,2])/sqrt(Rep)/0.68
    
    Lpred[i] <- median(Errdf[,3])
    Lpred.sd[i] <- mad(Errdf[,3])/sqrt(Rep)/0.68
    Lest[i] <- median(Errdf[,4])
    Lest.sd[i] <- mad(Errdf[,4])/sqrt(Rep)/0.68
    
    Wpred[i] <- median(Errdf[,5])
    Wpred.sd[i] <- mad(Errdf[,5])/sqrt(Rep)/0.68
    West[i] <- median(Errdf[,6])
    West.sd[i] <- mad(Errdf[,6])/sqrt(Rep)/0.68
    
    Upred[i] <- median(Errdf[,7])
    Upred.sd[i] <- mad(Errdf[,7])/sqrt(Rep)/0.68
    Uest[i] <- median(Errdf[,8])
    Uest.sd[i] <- mad(Errdf[,8])/sqrt(Rep)/0.68
  }
  GAdf <- data.frame("Cseq" = Cseq, 
                     "Ppred" = Ppred,"Ppred.sd" = Ppred.sd,"Pest" = Pest,"Pest.sd" = Pest.sd,
                     "Lpred" = Lpred,"Lpred.sd" = Lpred.sd,"Lest" = Lest,"Lest.sd" = Lest.sd,
                     "Wpred" = Wpred,"Wpred.sd" = Wpred.sd,"West" = West,"West.sd" = West.sd,
                     "Upred" = Upred,"Upred.sd" = Upred.sd,"Uest" = Uest,"Uest.sd" = Uest.sd)
  return(GAdf)
}

# Analysis FLR
#### Analysis FLR ###

GenerateDF_mean = function(Err.List, Cseq){
  n = length(Cseq)
  Rep = dim(Err.List[[1]])[1]
  
  Ppred = rep(0,n)
  Ppred.sd = rep(0,n)
  Pest = rep(0,n)
  Pest.sd = rep(0,n)
  
  Lpred = rep(0,n)
  Lpred.sd = rep(0,n)
  Lest = rep(0,n)
  Lest.sd = rep(0,n)
  
  Wpred = rep(0,n)
  Wpred.sd = rep(0,n)
  West = rep(0,n)
  West.sd = rep(0,n)
  
  Upred = rep(0,n)
  Upred.sd = rep(0,n)
  Uest = rep(0,n)
  Uest.sd = rep(0,n)
  
  for (i in 1:n) {
    Errdf <- log(Err.List[[i]])
    Ppred[i] <- mean(Errdf[,1])
    Ppred.sd[i] <- sd(Errdf[,1])/sqrt(Rep)
    Pest[i] <- mean(Errdf[,2])
    Pest.sd[i] <- sd(Errdf[,2])/sqrt(Rep)
    
    Lpred[i] <- mean(Errdf[,3])
    Lpred.sd[i] <- sd(Errdf[,3])/sqrt(Rep)
    Lest[i] <- mean(Errdf[,4])
    Lest.sd[i] <- sd(Errdf[,4])/sqrt(Rep)
    
    Wpred[i] <- mean(Errdf[,5])
    Wpred.sd[i] <-sd(Errdf[,5])/sqrt(Rep)
    West[i] <- mean(Errdf[,6])
    West.sd[i] <- sd(Errdf[,6])/sqrt(Rep)
    
    Upred[i] <- mean(Errdf[,7])
    Upred.sd[i] <- sd(Errdf[,7])/sqrt(Rep)
    Uest[i] <- mean(Errdf[,8])
    Uest.sd[i] <- sd(Errdf[,8])/sqrt(Rep)
  }
  GAdf <- data.frame("Cseq" = Cseq, 
                     "Ppred" = Ppred,"Ppred.sd" = Ppred.sd,"Pest" = Pest,"Pest.sd" = Pest.sd,
                     "Lpred" = Lpred,"Lpred.sd" = Lpred.sd,"Lest" = Lest,"Lest.sd" = Lest.sd,
                     "Wpred" = Wpred,"Wpred.sd" = Wpred.sd,"West" = West,"West.sd" = West.sd,
                     "Upred" = Upred,"Upred.sd" = Upred.sd,"Uest" = Uest,"Uest.sd" = Uest.sd)
  return(GAdf)
}

load("../data/data_more/FLR_U.RData")
Cseq = c(1e2,2e2,5e2,1e3,2e3,5e3,1e4)
Udf = GenerateDF(Err.List, Cseq = Cseq)

load("../data/data_more/FLR_Outlier.RData")
Cseq = c(1e2,2e2,5e2,1e3,2e3,5e3,1e4)
Outlierdf = GenerateDF(Err.List, Cseq = Cseq)

load("../data/data_more/FLR_MN.RData")
Cseq = c(1e2,2e2,5e2,1e3,2e3,5e3,1e4)
MNdf = GenerateDF(Err.List, Cseq = Cseq)

load("../data/data_more/FLR_MU3.RData")
Cseq = c(1e2,2e2,5e2,1e3,2e3,5e3,1e4)
MU3df = GenerateDF(Err.List, Cseq = Cseq)


PlotErr = function(Udf,MNdf, MU3df){
  m <- matrix(c(1,1,1,2,3,4), nrow = 2, ncol = 3, byrow = TRUE)
  layout(mat = m, heights = c(0.1,0.9))
  ## legend
  par(oma = c(0, 0, 0, 0), mar = c(0, 2, 0, 0))
  plot(1, type = "n", axes=FALSE, xlab="", ylab="")
  legend("bottom",legend = c("FPAS","FunprinSS","IMPO","UNIF"),
         col = c("black","red","blue","green"),pch = c(16,17,15,18),
         lty = c(1,2,4,5), lwd = c(2.5,2.5,2.5,2.5),horiz = TRUE, xpd = TRUE,bty = 'n',seg.len=5,
         text.font = 2, pt.cex = 2, text.width = 0.1, cex = 1.3)
  DF = list(Udf[3:7,], MNdf[3:7,], MU3df[3:7,])
  DFvec = c(TeX("$Normal$"),TeX("$Laplace$"),TeX("$t_3$"))
  ## Estimation Error
  for (i in 1:3) {
    GAdf = DF[[i]]
    par(mar = c(2.1,3.5,0,0.4))
    plot(GAdf$Cseq, GAdf$Pest, "l",lty = 1, lwd = 2,xlab = "",ylab = "", 
         axes = FALSE,log = "y",ylim = c(min(c(GAdf$Pest,GAdf$Lest,GAdf$West,GAdf$Uest)),max(c(GAdf$Pest,GAdf$Lest,GAdf$West,GAdf$Uest))))
    grid(4,4,lwd = 0.4, lty = 2, col = "lightgrey")
    mtext(DFvec[i],line = -3,adj = 0.8,cex = 0.9,font = 1.8)
    box(which = "plot", bty = "l")
    axis(side = 1,labels = TRUE)
    axis(side = 2,labels = TRUE)
    if(i == 1){
      mtext(TeX("$||\\tilde{\\beta}-\\widehat{\\beta}||$"), 
            side = 2, line = 1.55, cex = 0.9)
    }
    points(GAdf$Cseq,GAdf$Pest, pch = 16,cex = 1.3)
    arrows(GAdf$Cseq, GAdf$Pest-GAdf$Pest.sd, GAdf$Cseq, GAdf$Pest+GAdf$Pest.sd,length = 0.01,angle = 90, code = 3, col = "grey")
    # FunprinSS
    lines(GAdf$Cseq,GAdf$Lest, lty = 2, lwd = 2, col = "red")
    points(GAdf$Cseq,GAdf$Lest, pch = 17,col = "red", cex = 1.3)
    arrows(GAdf$Cseq, GAdf$Lest-GAdf$Lest.sd, GAdf$Cseq, GAdf$Lest+GAdf$Lest.sd,length = 0.01,angle = 90, code = 3,col = "grey")
    ## Weighted method
    lines(GAdf$Cseq,GAdf$West, lty = 4, lwd = 2, col = "blue")
    points(GAdf$Cseq,GAdf$West, pch = 15,col = "blue", cex = 1.3)
    arrows(GAdf$Cseq, GAdf$West-GAdf$West.sd, GAdf$Cseq, GAdf$West+GAdf$West.sd,length = 0.01,angle = 90, code = 3,col = "grey")
    # Uniform method
    lines(GAdf$Cseq,GAdf$Uest, lty = 5, lwd = 2, col = "green")
    points(GAdf$Cseq,GAdf$Uest, pch = 18,col = "green", cex = 1.3)
    arrows(GAdf$Cseq, GAdf$Uest-GAdf$Uest.sd, GAdf$Cseq, GAdf$Uest+GAdf$Uest.sd,length = 0.01,angle = 90, code = 3,col = "grey")
  }
  mtext("Subsampe Size",side = 1,outer = TRUE,line = 1.8, cex = 0.8)
}

pdf("../figs/FLR.pdf",height = 4, width = 8)
PlotErr(Udf,MNdf, MU3df)
dev.off()


## Generate Table
Cseq = c(1e2,2e2,5e2,1e3,2e3,5e3,1e4)

load("../data/data_more/FLR_MN.RData")
MNdf = GenerateDF_mean(Err.List, Cseq = Cseq)
MNdf_selected = round(MNdf[c(3,6,7),c(1,4,5,8,9,12,13,16,17)],digits = 3)

load("../data/data_more/FLR_U.RData")
Udf = GenerateDF_mean(Err.List, Cseq = Cseq)
Udf_selected = round(Udf[c(3,6,7),c(1,4,5,8,9,12,13,16,17)],digits = 3)

load("../data/data_more/FLR_MU3.RData")
MU3df = GenerateDF_mean(Err.List, Cseq = Cseq)
MU3df_selected = round(MU3df[c(3,6,7),c(1,4,5,8,9,12,13,16,17)],digits = 3)

cbind(t(Udf_selected),t(MNdf_selected),t(MU3df_selected))
xtable(cbind(t(Udf_selected),t(MNdf_selected),t(MU3df_selected)),digits = 3)






