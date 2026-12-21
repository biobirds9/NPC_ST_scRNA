setwd("final_results")

data = read.csv("AverageExpression_celltype.csv",row.names = 1)

colnames(data)=c("T cells","Plasma cells","Neutrophil","NK cells",
                 "Myeloid cells","B cells","Fibroblasts","Endothelial cells",
                 "Epithelial cells","Mast cells")

features = c("CD3D","CD3E","CD4","CD8A",
             "CD79A","IGHGP","JCHAIN","IGHG3","IGHG4","IGHG2","IGHG1",
             "S100A9","S100A8",
             "KLRF1","TRDC","KLRC1","KLRC2","GNLY","KLRD1",
             "CD14","CD68","APOC1","C1QA","C1QB","C1QC","FCN1",
             "CD19","CD79A","MS4A1",
             "COL1A1","LUM","COL3A1","DCN","COL6A1","COL6A2",
             "VWF","CLEC14A","ENG","PECAM1",
             "KRT14","KRT5","S100A14","MSMB",
             "TPSB2","TPSAB1","KIT","CLU")

data =data[features,]

pheatmap::pheatmap(data,cluster_rows = F,cluster_cols = F,
                   border_color = "grey",scale = "row",
                   cellwidth  = 20,cellheight = 10,gaps_row = c(4,11,13,19,26,29,35,39,43),
                   gaps_col = c(1,2,3,4,5,6,7,8,9),
                   color = colorRampPalette(c("navy", "white", "firebrick3"))(50),
                   )
