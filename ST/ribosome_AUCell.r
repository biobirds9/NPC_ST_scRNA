library(tidyverse)
library(clusterProfiler)
library(msigdbr) 
library(GSVA) 
library(GSEABase)
library(pheatmap)
library(limma)
library(BiocParallel)
library(dplyr)
library(AUCell) 
library(Seurat)
library(ggpubr)

malignant <- readRDS("malignant_cell_seurat_reduction_resolution0.2.rds")
cells_rankings <- AUCell_buildRankings(malignant@assays$RNA@data) 

geneSets = read.csv("RP_genes_31.csv")
geneSets = as.list(geneSets)

cells_AUC <- AUCell_calcAUC(geneSets, cells_rankings, aucMaxRank=nrow(cells_rankings)*0.1)

aucs <- as.numeric(getAUC(cells_AUC))
malignant$AUC<- aucs

library(ggraph)
ggplot(data.frame(malignant@meta.data, malignant@reductions$umap@cell.embeddings), aes(umap_1, umap_2, color=AUC)
) + geom_point( size=0.5
) + scale_color_viridis(option="A")  + theme_light(base_size = 15)+labs(title = " ")+
  theme(panel.border = element_rect(fill=NA,color="black", size=1, linetype="solid"))+
  theme(plot.title = element_text(hjust = 0.5))
ggboxplot(malignant@meta.data,"seurat_clusters","AUC",fill="seurat_clusters")


medians <- malignant@meta.data %>%group_by(seurat_clusters) %>%summarise(AUC = median(AUC, na.rm = TRUE)) %>%
  arrange(desc(AUC))
malignant$seurat_clusters <- factor(malignant$seurat_clusters, levels = medians$seurat_clusters)

malignant_score <- AddModuleScore(malignant,
                       features = geneSets,
                       ctrl = 100,
                       name = "RP_genes")
ggplot(data.frame(malignant_score@meta.data, malignant_score@reductions$umap@cell.embeddings), aes(umap_1, umap_2, color=RP_genes1)
) + geom_point( size=0.3
) + scale_color_viridis(option="A")  + theme_light(base_size = 15)+labs(title = " ")+
  theme(panel.border = element_rect(fill=NA,color="black", size=1, linetype="solid"))+
  theme(plot.title = element_text(hjust = 0.5))

ggboxplot(malignant_score@meta.data,"seurat_clusters","RP_genes1",fill="seurat_clusters")