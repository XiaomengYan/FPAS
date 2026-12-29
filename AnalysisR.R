reshapedf = function(Err.List,Cseq = c(1e2,2e2,5e2,1e3,2e3,5e3,1e4),R = 1){
  resdf = data.frame()
  for (i in c(3,6,7)) {
    fvedf = Err.List[[i]]
    resdf_tmp = data.frame("FV" = c(fvedf$FPAS_FV,fvedf$FPSS_FV,fvedf$IMPO_FV, fvedf$UNIF_FV),
                           "method" = rep(c("FPAS","FunprinSS","IMPO","UNIF"), rep(dim(fvedf)[1],4)),
                           "C" = rep(Cseq[i],dim(fvedf)[1], 4))
  resdf = rbind(resdf, resdf_tmp)
  }
  resdf$C = as.factor(resdf$C)
  resdf$method = as.factor(resdf$method)
  return(resdf)
}


{
  load("../data/data_more/R_1_U.RData")
resdf = reshapedf(Err.List)
ref1 = Err.List[[1]]$Full_FV[1]
library(ggplot2)
U1 <- ggplot(resdf, aes(x = C, y = FV, color = method)) + 
  geom_boxplot(lwd = 0.4,outlier.size = 0.3) + theme_bw() +
  scale_color_manual(values=c("black","red","blue","green")) + ylab("") + 
  xlab("Subsample Size (C)")+
  geom_hline(aes(yintercept=ref1),linetype = 5) +
  theme(legend.position = "top", legend.title = element_blank(),
        panel.grid.major = element_line(size = 0.5, linetype = 'dashed'), 
        panel.grid.minor = element_blank(),
        plot.margin = unit(c(0,0.2,0,-0.5), "cm"),
        axis.text.y = 
          element_text(angle = 60, 
                       hjust = 0.7),
        axis.title.y = 
          element_text(vjust = -3,size = 10),
        axis.title.x = 
          element_text(size = 10)) + 
  annotate(x = 3, y = max(resdf$FV),geom = "text",label = TeX("$R = 1$"))

load("../data/data_more/R_2_U.RData")
ref2 = Err.List[[1]]$Full_FV[1]
resdf = reshapedf(Err.List)
U2 <- ggplot(resdf, aes(x = C, y = FV, color = method)) + 
  geom_boxplot(lwd = 0.4,outlier.size = 0.35) + theme_bw() +
  scale_color_manual(values=c("black","red","blue","green")) + ylab("") + 
  xlab("Subsample Size (C)")+
  geom_hline(aes(yintercept=ref2),linetype = 5) +
  theme(legend.position = "top", legend.title = element_blank(),
        panel.grid.major = element_line(size = 0.5, linetype = 'dashed'), 
        panel.grid.minor = element_blank(),
        plot.margin = unit(c(0,0.2,0,-0.5), "cm"),
        axis.text.y = 
          element_text(angle = 60, 
                       hjust = 0.7),
        axis.title.y = 
          element_text(vjust = -3,size = 10),
        axis.title.x = 
          element_text(size = 10)) + 
  annotate(x = 3, y = max(resdf$FV),geom = "text",
           label = TeX("$R = 2$"))

load("../data/data_more/R_3_U.RData")
ref3 = Err.List[[1]]$Full_FV[1]
resdf = reshapedf(Err.List)
U3 <- ggplot(resdf, aes(x = C, y = FV, color = method)) + 
  geom_boxplot(lwd = 0.4,outlier.size = 0.3) + theme_bw() +
  scale_color_manual(values=c("black","red","blue","green")) + ylab("") + 
  xlab("Subsample Size (C)")+
  geom_hline(aes(yintercept=ref3),linetype = 5) +
  theme(legend.position = "top", 
        legend.title = element_blank(),
        panel.grid.major = element_line(size = 0.5, linetype = 'dashed'), 
        panel.grid.minor = element_blank(),
        plot.margin = unit(c(0,0.2,0,-0.5), "cm"),
        axis.text.y = 
          element_text(angle = 60, 
                       hjust = 0.7),
        axis.title.y = 
          element_text(vjust = -3,size = 10),
        axis.title.x = 
          element_text(size = 10))+
  annotate(x = 3, y = max(resdf$FV),geom = "text",label = TeX("$R = 3$"))
}

library(ggpubr)
library(grid)
pdf("../figs/R_normal.pdf",height = 3, width = 9)
figure <- ggarrange(U1,U2,U3, nrow = 1, 
          common.legend = TRUE)
annotate_figure(figure, 
                left = textGrob(TeX("$\\widetilde{FV}$"), 
                                        rot = 90, 
                                        vjust = 1, 
                                        gp = gpar(cex = 1)))
dev.off()


## laplace

{

  load("../data/data_more/R_1_MN.RData")
  resdf = reshapedf(Err.List)
  ref1 = Err.List[[1]]$Full_FV[1]
  library(ggplot2)
  MN1 <- ggplot(resdf, aes(x = C, y = FV, color = method)) + 
    geom_boxplot(lwd = 0.4,outlier.size = 0.3) + theme_bw() +
    scale_color_manual(values=c("black","red","blue","green")) + ylab("")  + 
    xlab("Subsample Size (C)")+
    geom_hline(aes(yintercept=ref1),linetype = 5) +
    theme(legend.position = "top", legend.title = element_blank(),
          panel.grid.major = element_line(size = 0.5, linetype = 'dashed'), 
          panel.grid.minor = element_blank(),
          plot.margin = unit(c(0,0.2,0,-0.5), "cm"),
          axis.text.y = 
            element_text(angle = 60, 
                         hjust = 0.7),
          axis.title.y = 
            element_text(vjust = -3,size = 10),
          axis.title.x = 
            element_text(size = 10)) + 
    annotate(x = 3, y = max(resdf$FV),geom = "text",label = TeX("$R = 1$"))
  
  load("../data/data_more/R_2_MN.RData")
  resdf = reshapedf(Err.List)
  ref2 = Err.List[[1]]$Full_FV[1]
  MN2<- ggplot(resdf, aes(x = C, y = FV, color = method)) + 
    geom_boxplot(lwd = 0.4,outlier.size = 0.35) + theme_bw() +
    scale_color_manual(values=c("black","red","blue","green")) + ylab("") +
    xlab("Subsample Size (C)")+
    geom_hline(aes(yintercept=ref2),linetype = 5) +
    theme(legend.position = "top", legend.title = element_blank(),
          panel.grid.major = element_line(size = 0.5, linetype = 'dashed'), 
          panel.grid.minor = element_blank(),
          plot.margin = unit(c(0,0.2,0,-0.5), "cm"),
          axis.text.y = 
            element_text(angle = 60, 
                         hjust = 0.7),
          axis.title.y = 
            element_text(vjust = -3,size = 10),
          axis.title.x = 
            element_text(size = 10)) + 
    annotate(x = 3, y = max(resdf$FV),geom = "text",label = TeX("$R = 2$"))
  
  load("../data/data_more/R_3_MN.RData")
  resdf = reshapedf(Err.List)
  ref3 = Err.List[[1]]$Full_FV[1]
  MN3 <- ggplot(resdf, aes(x = C, y = FV, color = method)) + 
    geom_boxplot(lwd = 0.4,outlier.size = 0.3) + theme_bw() +
    scale_color_manual(values=c("black","red","blue","green")) + ylab("") +  
    xlab("Subsample Size (C)")+
    geom_hline(aes(yintercept=ref3),linetype = 5) +
    theme(legend.position = "top", 
          legend.title = element_blank(),
          panel.grid.major = element_line(size = 0.5, linetype = 'dashed'), 
          panel.grid.minor = element_blank(),
          plot.margin = unit(c(0,0.2,0,-0.5), "cm"),
          axis.text.y = 
            element_text(angle = 60, 
                         hjust = 0.7),
          axis.title.y = 
            element_text(vjust = -3,size = 10),
          axis.title.x = 
            element_text(size = 10))+
    annotate(x = 3, y = max(resdf$FV),geom = "text",label = TeX("$R = 3$"))

}
library(ggpubr)
library(grid)
pdf("../figs/R_laplace.pdf",height = 3, width = 9)
figure <- ggarrange(MN1,MN2,MN3, nrow = 1, 
                    common.legend = TRUE)
annotate_figure(figure, left = textGrob(TeX("$\\widetilde{FV}$"), 
                                        rot = 90, 
                                        vjust = 1, 
                                        gp = gpar(cex = 1)))
dev.off()



## t3

{
  
  load("../data/data_more/R_1_MU3.RData")
  resdf = reshapedf(Err.List)
  ref1 = Err.List[[1]]$Full_FV[1]
  library(ggplot2)
  MU1 <- ggplot(resdf, aes(x = C, y = FV, color = method)) + 
    geom_boxplot(lwd = 0.4,outlier.size = 0.3) + theme_bw() +
    scale_color_manual(values=c("black","red","blue","green")) + ylab("") +
    xlab("Subsample Size (C)")+
    geom_hline(aes(yintercept=ref1),linetype = 5) +
    theme(legend.position = "top", legend.title = element_blank(),
          panel.grid.major = element_line(size = 0.5, linetype = 'dashed'), 
          panel.grid.minor = element_blank(),
          plot.margin = unit(c(0,0.2,0,-0.5), "cm"),
          axis.text.y = 
            element_text(angle = 60, 
                         hjust = 0.7),
          axis.title.y = 
            element_text(vjust = -3,size = 10),
          axis.title.x = 
            element_text(size = 10)) + 
    annotate(x = 3, y = max(resdf$FV),geom = "text",label = TeX("$R = 1$"))
  
  load("../data/data_more/R_2_MU3.RData")
  resdf = reshapedf(Err.List)
  ref2 = Err.List[[1]]$Full_FV[1]
  MU2<- ggplot(resdf, aes(x = C, y = FV, color = method)) + 
    geom_boxplot(lwd = 0.4,outlier.size = 0.35) + theme_bw() +
    scale_color_manual(values=c("black","red","blue","green")) + ylab("") +
    xlab("Subsample Size (C)")+
    geom_hline(aes(yintercept=ref2),linetype = 5) +
    theme(legend.position = "top", legend.title = element_blank(),
          panel.grid.major = element_line(size = 0.5, linetype = 'dashed'), 
          panel.grid.minor = element_blank(),
          plot.margin = unit(c(0,0.2,0,-0.5), "cm"),
          axis.text.y = 
            element_text(angle = 60, 
                         hjust = 0.7),
          axis.title.y = 
            element_text(vjust = -3,size = 10),
          axis.title.x = 
            element_text(size = 10)) + 
    annotate(x = 3, y = max(resdf$FV),geom = "text",label = TeX("$R = 2$"))
  
  load("../data/data_more/R_3_MU3.RData")
  resdf = reshapedf(Err.List)
  ref3 = Err.List[[1]]$Full_FV[1]
  MU3 <- ggplot(resdf, aes(x = C, y = FV, color = method)) + 
    geom_boxplot(lwd = 0.4,outlier.size = 0.3) + theme_bw() +
    scale_color_manual(values=c("black","red","blue","green")) + ylab("") +
    xlab("Subsample Size (C)")+
    geom_hline(aes(yintercept=ref3),linetype = 5) +
    theme(legend.position = "top", 
          legend.title = element_blank(),
          panel.grid.major = element_line(size = 0.5, linetype = 'dashed'), 
          panel.grid.minor = element_blank(),
          plot.margin = unit(c(0,0.2,0,-0.5), "cm"),
          axis.text.y = 
            element_text(angle = 60, 
                         hjust = 0.7),
          axis.title.y = 
            element_text(vjust = -3,size = 10),
          axis.title.x = 
            element_text(size = 10))+
    annotate(x = 3, y = max(resdf$FV),geom = "text",label = TeX("$R = 3$"))
  
}
library(ggpubr)
library(grid)
pdf("../figs/R_t3.pdf",height = 3, width = 9)
figure <- ggarrange(MU1,MU2,MU3, nrow = 1, 
                    common.legend = TRUE)
annotate_figure(figure, left = textGrob(TeX("$\\widetilde{FV}$"), 
                                        rot = 90, 
                                        vjust = 1, 
                                        gp = gpar(cex = 1)))
dev.off()

# Outlier: Gaussian Mixture Normal

{
  
  load("../data/data_more/R_1_Outlier.RData")
  resdf = reshapedf(Err.List)
  library(ggplot2)
  O1 <- ggplot(resdf, aes(x = C, y = FV, color = method)) + 
    geom_boxplot(lwd = 0.4,outlier.size = 0.3) + theme_bw() +
    scale_color_manual(values=c(1,2,4,3)) + ylab("") + ylim(c(0.65,0.85)) + 
    xlab("Subsample Size (C)")+
    geom_hline(aes(yintercept=Err.List[[1]]$Full_FV[1]),linetype = 5) +
    theme(legend.position = "top", legend.title = element_blank(),
          panel.grid.major = element_line(size = 0.5, linetype = 'dashed'), 
          panel.grid.minor = element_blank(),
          plot.margin = unit(c(0,0.2,0,-0.5), "cm"),
          axis.text.y = 
            element_text(angle = 60, 
                         hjust = 0.7),
          axis.title.y = 
            element_text(vjust = -3,size = 10),
          axis.title.x = 
            element_text(size = 10)) + 
    annotate(x = 3, y = 0.850,geom = "text",label = TeX("$R = 1$"))
  
  load("../data/data_more/R_2_Outlier.RData")
  resdf = reshapedf(Err.List)
  O2<- ggplot(resdf, aes(x = C, y = FV, color = method)) + 
    geom_boxplot(lwd = 0.4,outlier.size = 0.35) + theme_bw() +
    scale_color_manual(values=c(1,2,4,3)) + ylab("") + ylim(c(0.85,0.92)) + 
    xlab("Subsample Size (C)")+
    geom_hline(aes(yintercept=Err.List[[1]]$Full_FV[2]),linetype = 5) +
    theme(legend.position = "top", legend.title = element_blank(),
          panel.grid.major = element_line(size = 0.5, linetype = 'dashed'), 
          panel.grid.minor = element_blank(),
          plot.margin = unit(c(0,0.2,0,-0.5), "cm"),
          axis.text.y = 
            element_text(angle = 60, 
                         hjust = 0.7),
          axis.title.y = 
            element_text(vjust = -3,size = 10),
          axis.title.x = 
            element_text(size = 10)) + 
    annotate(x = 3, y = 0.92,geom = "text",label = TeX("$R = 2$"))
  
  load("../data/data_more/R_3_Outlier.RData")
  resdf = reshapedf(Err.List)
  O3 <- ggplot(resdf, aes(x = C, y = FV, color = method)) + 
    geom_boxplot(lwd = 0.4,outlier.size = 0.3) + theme_bw() +
    scale_color_manual(values=c(1,2,4,3)) + ylab("") + ylim(c(0.91,0.96)) +
    xlab("Subsample Size (C)")+
    geom_hline(aes(yintercept=Err.List[[1]]$Full_FV[3]),linetype = 5) +
    theme(legend.position = "top", 
          legend.title = element_blank(),
          panel.grid.major = element_line(size = 0.5, linetype = 'dashed'), 
          panel.grid.minor = element_blank(),
          plot.margin = unit(c(0,0.2,0,-0.5), "cm"),
          axis.text.y = 
            element_text(angle = 60, 
                         hjust = 0.7),
          axis.title.y = 
            element_text(vjust = -3,size = 10),
          axis.title.x = 
            element_text(size = 10))+
    annotate(x = 3, y = 0.96,geom = "text",label = TeX("$R = 3$"))
  
}
library(ggpubr)
library(grid)
pdf("../figs/R_Outlier.pdf",height = 4, width = 9)
figure <- ggarrange(O1,O2,O3, nrow = 1, 
                    common.legend = TRUE)
annotate_figure(figure, left = textGrob(TeX("$\\widetilde{FV}$"), 
                                        rot = 90, 
                                        vjust = 1, 
                                        gp = gpar(cex = 1)))
dev.off()

###################################### 
# Give Up the plot, use table to report 
#################################
reshapedf_table = function(Err.List){
  resdf = matrix(0,ncol = 4, nrow = 4)
  index = c(2,5)
  for (i in 1:2) {
    fvedf = Err.List[[index[i]]][,2:5]
    fve = apply(fvedf, 2, mean)
    fve.sd = apply(fvedf, 2, sd)/10
    resdf[,2*(i-1)+1] = fve
    resdf[,2*i] = fve.sd
  }
  return(resdf)
}

load("../data/data_more/R_1_U.RData")
UR1 = reshapedf_table(Err.List)
load("../data/data_more/R_2_U.RData")
UR2 = reshapedf_table(Err.List)
load("../data/data_more/R_3_U.RData")
UR3 = reshapedf_table(Err.List)
Udf = round(cbind(UR1,UR2,UR3),3)

load("../data/data_more/R_1_Outlier.RData")
OR1 = reshapedf_table(Err.List)
load("../data/data_more/R_2_Outlier.RData")
OR2 = reshapedf_table(Err.List)
load("../data/data_more/R_3_Outlier.RData")
OR3 = reshapedf_table(Err.List)
Odf = round(cbind(OR1,OR2,OR3),3)
Err.List[[1]]$Full_FV[1:3]

load("../data/data_more/R_1_MN.RData")
MNR1 = reshapedf_table(Err.List)
load("../data/data_more/R_2_MN.RData")
MNR2 = reshapedf_table(Err.List)
load("../data/data_more/R_3_MN.RData")
MNR3 = reshapedf_table(Err.List)
MNdf = round(cbind(MNR1,MNR2,MNR3),3)




load("../data/data_more/R_1_MU3.RData")
MU3R1 = reshapedf_table(Err.List)
load("../data/data_2.5/R_2_MU3.RData")
MU3R2 = reshapedf_table(Err.List)
load("../data/data_2.5/R_3_MU3.RData")
MU3R3 = reshapedf_table(Err.List)
MU3df = round(cbind(MU3R1,MU3R2,MU3R3),3)
xtable(MU3df)
