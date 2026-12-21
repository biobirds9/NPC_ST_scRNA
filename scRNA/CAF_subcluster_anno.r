library(Seurat)

Fibroblasts <- readRDS("Fibroblasts_seurat_reduction_resolution0.8.rds")

my_palette=c("#A29CC9","#84018D","#874888","#A29CC9","#9273D1",
             "#0A059A","#8E3D92","#AC90C1","#872FDF")

#Pericytes and vcaf
DoHeatmap(Fibroblasts,features = c("RGS5","NDUFA4L2","COL4A1","HIGD1B","COX4I2",
                                   "COL4A2","MYH11","RERGL","ADIRF","ACTA2","BCAM","MCAM"))

#mcaf
DoHeatmap(Fibroblasts,features = c("MMP11","POSTN","COL1A1","COMP","COL10A1","COL11A1"))

#icaf
DoHeatmap(Fibroblasts,features = c("CFD","PLA2G2A","APOD","PI16","CXCL14","PRG4"))
FeaturePlot(Fibroblasts,features = c("PLA2G2A","CFD","CD34","CD248"))

#tcaf
DoHeatmap(Fibroblasts,features = c("ENO1","BNIP3","GAPDH","PGK1","NDRG1","TMEM158"))

#hsp_tcaf
DoHeatmap(Fibroblasts,features = c("HSPH1","VEGFA","CCNL1","VMP1","SAT1"))

#ifn caf
DoHeatmap(Fibroblasts,features = c("CCL5","CXCL11","CXCL10","CXCL9","CCL19","CST1"))

#apcaf
DoHeatmap(Fibroblasts,features = c("CXCR4","HLA-DRB1","HLA-DRA","CD74","IGLC2","IGKC"))

#rcaf
DoHeatmap(Fibroblasts,features = c("CCL21","IGFBP5","CCL2","C2orf40","APOE"))
FeaturePlot(Fibroblasts,features = c("CCL21","CCL19"))

#Dcaf
DoHeatmap(Fibroblasts,features = c("STMN1","PTTG1","H2AFZ","CENPF","MKI67","TOP2A"))

DoHeatmap(Fibroblasts,features = c("FAP","PDPN","ACTA2","PLA2G2A","CD34","CFD","MMP11",
                                   "COL1A1","POSTN","MME","NDRG1","ENO1","RGS5","MCAM",
                                   "CCL21","CCL19","HLA-DRA","CD74","MKI67","IDO1","HSPH1"))

DoHeatmap(Fibroblasts,features = c("MMP11","COL1A1","POSTN",
                                   "PLA2G2A","CD34","CFD",
                                   "MCAM",
                                   "MME","NDRG1","ENO1",
                                   "HSPH1",
                                   "IDO1",
                                   "HLA-DRA","HLA-DRB1","CD74",
                                   "CCL21","CCL19",
                                   "MKI67",
                                   "FAP"))

DoHeatmap(Fibroblasts,features = c("MMP11","COL1A1","POSTN","CDH11",
                                   "PLA2G2A","CD34","CFD","C3","CXCL12","CD248",
                                   "MCAM","ACTA2","RGS5",
                                   "MME","NDRG1","ENO1","POSTN","HSPH1",
                                   "IDO1",
                                   "HLA-DRA","HLA-DRB1","CD74","ACTA2",
                                   "CCL21","CCL19","ACTA2",
                                   "MKI67",
                                   "FAP"))

DoHeatmap(Fibroblasts,features = c("MMP11","POSTN","CDH11","COL11A1",
                                   "COL8A1","COMP","VCAN","INHBA","BGN","MGP",#mCAF
                                   "PLA2G2A","CD34","CFD","C3","CXCL12","CD248",
                                   "CXCL14","IL6","DPP4",#iCAF
                                   "MCAM","ACTA2","NOTCH3",#vCAF  ǿ ұ  RGS5
                                   "RGS5","RERGL","MYH11",#  ϸ    ǿ ұ       
                                   "MME","NDRG1","ENO1","PDPN","TMEM158","VEGFA","HSPH1","HSP90AA1",#tCAF
                                   "IDO1","CXCL9","CXCL10","CXCL11",#ifnCAF
                                   "HLA-DRA","HLA-DRB1","CD74",#apCAF
                                   "CCL21","CCL19",#rCAF
                                   "MKI67","TUBA1B",#dCAF
                                   "FAP"))

  
Fibroblasts = subset(Fibroblasts,RNA_snn_res.1.4 != "14")

Fibroblasts$celltype_subset = NA
Fibroblasts <- RenameIdents(Fibroblasts,
                    "0" = "mCAF",
                    '1' = "mCAF",
                    '2' = "vCAF",
                    '3' = "vCAF",
                    '4' = "Keloids_CAF",
                    '5' = "Keloids_CAF",
                    '6' = "PN-2_CAF",
                    '7' = "pericytes",
                    '8' = "iCAF",
                    '9' = "mCAF",
                    "10" = "HSP_tCAF",
                    '11' = "RN-2_CAF",
                    '12' = "rCAF",
                    '13' = "mCAF",
                    '15' = "mCAF")

Fibroblasts$celltype_subset = Idents(Fibroblasts)

DimPlot(Fibroblasts,pt.size = 1.2,cols = my_palette,label = T,
        label.size = 4,label.color = "#0A059A")


DimPlot(Fibroblasts, group.by = "group",pt.size = 1.2,cols = my_palette)
DimPlot(Fibroblasts, pt.size = 1.2, cols = my_palette, group.by="orig.ident")

all.markers = FindAllMarkers(Fibroblasts,min.pct = 0.25, logfc.threshold = 0.25, only.pos = TRUE)

write.table(all.markers, "CAF_subcluster.xls", col.names = T, row.names = F, sep = "\t")
