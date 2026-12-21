library(AUCell) 
library(Seurat)

NPC <- readRDS("NPC_clustering_resolution_0.15_harmony_after.rds")
cells_rankings <- AUCell_buildRankings(NPC@assays$Spatial@data) 

geneSets = read.csv("differentiation_state_50.csv")
geneSets = as.list(geneSets)


cells_AUC <- AUCell_calcAUC(geneSets, cells_rankings, aucMaxRank=nrow(cells_rankings)*0.1)

aucs <- as.numeric(getAUC(cells_AUC))
NPC$AUC<- aucs
saveRDS(NPC,"NPC_differentiation_state_344_AUCell.rds")

