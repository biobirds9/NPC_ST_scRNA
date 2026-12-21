library(tidyverse)
library(clusterProfiler)
library(msigdbr)  #install.packages("msigdbr")
library(GSVA) 
library(GSEABase)
library(pheatmap)
library(limma)
library(BiocParallel)
library(dplyr)
library(AUCell) 
library(Seurat)
library(ggpubr)

Tex <- readRDS("Tex.rds")
cells_rankings <- AUCell_buildRankings(Tex@assays$RNA@data) 

prog_Tex = c("TOX","CD27","CXCL13","TCF7","SLAMF6","CD28","CD200")
cells_AUC <- AUCell_calcAUC(prog_Tex, cells_rankings, aucMaxRank=nrow(cells_rankings)*0.1)
aucs <- as.numeric(getAUC(cells_AUC))
Tex$prog_Tex<- aucs

term_Tex = c("CTLA4","HAVCR2","LAG3","PDCD1","LAYN","TIGIT")
cells_AUC <- AUCell_calcAUC(term_Tex, cells_rankings, aucMaxRank=nrow(cells_rankings)*0.1)
aucs <- as.numeric(getAUC(cells_AUC))
Tex$term_Tex<- aucs

#effect = c("IFNG","TNFA")
#cells_AUC <- AUCell_calcAUC(effect, cells_rankings, aucMaxRank=nrow(cells_rankings)*0.1)
#aucs <- as.numeric(getAUC(cells_AUC))
#Tex$effect<- aucs

stress = c("NR4A1","NR4A2","NR4A3","HSPH1","HSP90AA1","HSPA1B","HSPD1","HSPA1A","HSP90AB1")
cells_AUC <- AUCell_calcAUC(stress, cells_rankings, aucMaxRank=nrow(cells_rankings)*0.1)
aucs <- as.numeric(getAUC(cells_AUC))
Tex$stress<- aucs

saveRDS(Tex,"Tex_AUCell.rds")

