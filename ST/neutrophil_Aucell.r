library(AUCell) 
library(Seurat)


NPC <- readRDS("NPC_spatial.rds")
cells_rankings <- AUCell_buildRankings(NPC@assays$Spatial@data) 

geneSets = read.csv("C0_top20.csv")
geneSets = as.list(geneSets)
cells_AUC <- AUCell_calcAUC(geneSets, cells_rankings, aucMaxRank=nrow(cells_rankings)*0.1)
aucs <- as.numeric(getAUC(cells_AUC))
NPC$C0_top20<- aucs

geneSets = read.csv("C1_top20.csv")
geneSets = as.list(geneSets)
cells_AUC <- AUCell_calcAUC(geneSets, cells_rankings, aucMaxRank=nrow(cells_rankings)*0.1)
aucs <- as.numeric(getAUC(cells_AUC))
NPC$C1_top20<- aucs

geneSets = read.csv("C2_top20.csv")
geneSets = as.list(geneSets)
cells_AUC <- AUCell_calcAUC(geneSets, cells_rankings, aucMaxRank=nrow(cells_rankings)*0.1)
aucs <- as.numeric(getAUC(cells_AUC))
NPC$C2_top20<- aucs


geneSets = read.csv("C3_top20.csv")
geneSets = as.list(geneSets)
cells_AUC <- AUCell_calcAUC(geneSets, cells_rankings, aucMaxRank=nrow(cells_rankings)*0.1)
aucs <- as.numeric(getAUC(cells_AUC))
NPC$C3_top20<- aucs


saveRDS(NPC,"NPC_neutrophil_subcelltype_AUcell.rds")