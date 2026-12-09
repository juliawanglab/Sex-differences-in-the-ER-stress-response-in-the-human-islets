# pseudotime
## Pseudotime analysis with slingshot
## Adapted from this tutorial:https://kstreet13.github.io/bioc2020trajectories/articles/workshopTrajectories.html
#and this: https://hectorrdb.github.io/condimentsPaper/articles/TGFB.html

library(slingshot)
library(RColorBrewer)
library(SingleCellExperiment)
library(scales)
library(viridis)
library(UpSetR)
library(pheatmap)
library(msigdbr)
library(fgsea)
library(knitr)
library(ggplot2)
library(gridExtra)
library(tradeSeq)
library(cowplot)

## focusing on beta cells
## further clean up the beta cell population and only retain those cells with consensus annotation between our own pipeline and azimuth

Idents(ERstress.integrated)=ERstress.integrated$cell.type.final
beta = subset(ERstress.integrated,idents="beta")

Idents(beta) = beta$cell.type.azimuth
beta.sub = subset(beta,idents="beta")

DimPlot(beta, reduction = "umap.rpca",  group.by="sex",label = FALSE, pt.size = 0.5,raster=FALSE,alpha=0.4) 
DimPlot(beta.sub, reduction = "umap.rpca",  group.by="sex",label = FALSE, pt.size = 0.5,raster=FALSE,alpha=0.4) 



# Convert to singleCellExperiment
beta_sce <- as.SingleCellExperiment(beta.sub, assay = "RNA")

library(slingshot)
beta_sce = slingshot(beta_sce,reducedDim='UMAP.RPCA', clusterLabels=colData(beta_sce)$condition,start.clus="0h_Tg", dist.method="mnn",approx_points=100)

# Boxplot comparing the pseudotimes of samples with different Tg treatment
library(ggpmisc)
library(ggpubr)
library(ggplot2)

meta.data.beta <-data.frame(cbind(beta_sce$condition,beta_sce$sex,beta_sce$slingPseudotime_1))
rownames(meta.data.beta)=colnames(beta_sce)
colnames(meta.data.beta)=c("condition","sex","slingPseudotime_1")
meta.data.beta$condition = factor(meta.data.beta$condition)
meta.data.beta$sex = factor(meta.data.beta$sex)
meta.data.beta$slingPseudotime_1 = as.numeric(meta.data.beta$slingPseudotime_1)
my_comparisons <- list(c('0h_Tg','12h_Tg'),c('0h_Tg','48h_Tg'),c('12h_Tg','48h_Tg'))

pdf('test.pdf',height=7,width=3)
ggplot(meta.data.beta, aes(x=condition,y=slingPseudotime_1,fill=condition)) +     
  geom_boxplot(outlier.shape=NA) + 
  scale_y_continuous(limits=c(0,15))+
  #stat_compare_means(comparisons=my_comparisons)+
  theme(text = element_text(size=20)) + 
  theme(legend.position = "none") +
  theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(),panel.background = element_blank(), axis.line = element_line(colour = "black"))
dev.off()


