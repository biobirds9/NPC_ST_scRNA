library(Seurat)
library(ggplot2)
library(stringr)

# Read single-cell transcriptome data
single_cell = readRDS("neutrophil_seurat_reduction_resolution0.3.rds")

table(single_cell$seurat_clusters)

S100A12_TAN = c(0)
PDE4B_TAN = c(1)
CCL3_TAN = c(2)
ISG15_TAN = c(3)
CD69_TAN = c(4)

current.cluster.ids <- c(S100A12_TAN,
                         PDE4B_TAN,
                         CCL3_TAN,
                         ISG15_TAN,
                         CD69_TAN)

new.cluster.ids <- c(rep("S100A12+TAN", length(S100A12_TAN)),
                     rep("PDE4B+TAN", length(PDE4B_TAN)),
                     rep("CCL3+TAN", length(CCL3_TAN)),
                     rep("ISG15+TAN", length(ISG15_TAN)),
                     rep("CD69+TAN", length(CD69_TAN)))

single_cell@meta.data$subcelltype <- plyr::mapvalues(x = as.integer(as.character(single_cell@meta.data$seurat_clusters)),
                                                      from = current.cluster.ids, to = new.cluster.ids)
write.csv(single_cell@meta.data, "neutrophil_metadata_subcelltype.csv")

tsne_plot = DimPlot(single_cell, reduction = "tsne", cols = my_palette, group.by = "subcelltype")
ggsave("neutrophil_results_resolution0.3/TSNE_celltype_plot.pdf", plot = tsne_plot)

umap_plot = DimPlot(single_cell, reduction = "umap", cols = my_palette, group.by = "subcelltype")
ggsave("neutrophil_results_resolution0.3/UMAP_celltype_plot.pdf", plot = umap_plot)

saveRDS(single_cell, "neutrophil_subcelltype_anno.rds")