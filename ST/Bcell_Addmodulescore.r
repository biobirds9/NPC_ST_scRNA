library(AUCell) 
library(Seurat)


NPC <- readRDS("NPC_spatial.rds")

NPC = subset(NPC,B_cells > 0.05)
SpatialFeaturePlot(NPC,features = "B_cells",image.alpha = 0.3)

#####################top20#####################
clusters_top20 = read.csv("Bm_top20.csv")

Bm_FCRL4_top20 = list(clusters_top20$Bm_FCRL4)
Bm_top20 = list(clusters_top20$Bm)

######Bm_FCRL4
Score_NPC_top20 = AddModuleScore(NPC,
                                 features =Bm_FCRL4_top20,
                                 nbin = 32,
                                 name = 'Bm_FCRL4_top20_score')
SpatialFeaturePlot(Score_NPC_top20, 
                   features = 'Bm_FCRL4_top20_score1',
                   image.alpha = 0.3,
                   pt.size.factor = 1.6,max.cutoff = "q99",min.cutoff = 0)
######Bm
Score_NPC_top20 = AddModuleScore(Score_NPC_top20,
                                 features = Bm_top20,
                                 nbin = 32,
                                 name = 'Bm_top20_score')
SpatialFeaturePlot(Score_NPC_top20, 
                   features = 'Bm_top20_score1',
                   image.alpha = 0.3,
                   pt.size.factor = 1.6,max.cutoff = "q99",min.cutoff = 0)
