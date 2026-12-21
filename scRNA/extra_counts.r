library(Seurat)

single_cell = readRDS("Bcell_subcelltype_anno_second.rds")
single_cell = subset(single_cell,subcelltype_second == " Bm" | subcelltype_second == "Bm-FCRL4")
table(single_cell$subcelltype_second)

write.csv(t(as.matrix(single_cell@assays$RNA@counts)),file = "Bm_counts.csv")  
