library(AUCell) 
library(Seurat)

NPC <- readRDS("E:/NPC_sc_sp/sp/NPC_spatial.rds")

NPC = subset(NPC,Fibroblasts > 0.05)
SpatialFeaturePlot(NPC,features = "Fibroblasts",image.alpha = 0.3)

clusters_top50 = read.csv("CAF_subcelltype_top50.csv")

mCAF_top50 = list(clusters_top50$mCAF)

######mCAF
Score_NPC_top50 = AddModuleScore(NPC,
                                 features = mCAF_top50,
                                 nbin = 35,
                                 name = 'mCAF_top50_score')
SpatialFeaturePlot(Score_NPC_top50, 
                   features = 'mCAF_top50_score1',
                   image.alpha = 0.3,
                   pt.size.factor = 1.6,max.cutoff = "q99",min.cutoff = 0)
