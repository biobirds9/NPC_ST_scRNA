library(Seurat)
library(ggplot2)
library(stringr)
library(tidyr)
library(dplyr)


# Read single-cell transcriptome data
single_cell = readRDS("single_cell_celltype_anno.rds")
single_cell = subset(single_cell, subset = celltype == "B cells" | celltype == "Plasma cells")
table(single_cell$celltype)

dir.create("B_results_resolution1.2")

Elbow_plot = ElbowPlot(single_cell, ndims = 50)
ggsave("B_results_resolution1.2/Elbow_plot.pdf", plot = Elbow_plot)

# Clustering analysis (graph-based clustering)
single_cell = FindNeighbors(single_cell, dims = 1:30)  # dims = 1:n; choose the point where the first elbow appears
single_cell = FindClusters(single_cell, resolution = 1.2)  # resolution between 0 and 1, typically 0.4-0.6; higher values yield more clusters

# === Nonlinear dimensionality reduction === #
single_cell = RunTSNE(single_cell, dims = 1:30)  # must match dims above
# Visualize dimensionality reduction
# tsne_plot = DimPlot(single_cell, reduction = "tsne", cols = my_palette)
# ggsave("T_results_resolution1.4/TSNE_plot.pdf", plot = tsne_plot)
# tsne_plot = DimPlot(single_cell, cols = my_palette, reduction = "tsne", group.by = "orig.ident")
# ggsave("T_results_resolution1.4/TSNE_ident_plot.pdf", plot = tsne_plot)
# tsne_plot = DimPlot(single_cell, cols = my_palette, reduction = "tsne", group.by = "group")
# ggsave("T_results_resolution1.4/TSNE_group_plot.pdf", plot = tsne_plot)

# === Nonlinear dimensionality reduction === #
single_cell = RunUMAP(single_cell, dims = 1:30)
# Visualize dimensionality reduction results
umap_plot = DimPlot(single_cell, reduction = "umap", cols = my_palette)
ggsave("B_results_resolution1.2/UMAP_plot.pdf", plot = umap_plot)
umap_plot = DimPlot(single_cell, reduction = "umap", cols = my_palette, group.by = "orig.ident")
ggsave("B_results_resolution1.2/UMAP_ident_plot.pdf", plot = umap_plot)
umap_plot = DimPlot(single_cell, reduction = "umap", cols = my_palette, group.by = "group")
ggsave("B_results_resolution1.2/UMAP_group_plot.pdf", plot = umap_plot)
# Save results
saveRDS(single_cell, "B_cell_seurat_reduction1.2.rds")

single_cell.markers = FindAllMarkers(single_cell, min.pct = 0.25, logfc.threshold = 0.25, only.pos = TRUE)
all.markers = single_cell.markers %>% select(gene, everything())  # pipe operator passes the result of the previous function to the next

# Select top 10 marker genes per cluster based on fold change
top10 = all.markers %>% group_by(cluster) %>% top_n(n = 10, wt = avg_log2FC)

# Save marker genes
write.table(all.markers, "B_results_resolution1.2/all_Markers_of_each_clusters.xls", col.names = T, row.names = F, sep = "\t")
write.table(top10, "B_results_resolution1.2/top10_Markers_of_each_clusters.xls", col.names = T, row.names = F, sep = "\t")

# Match gene names
formated_extra_gene = CaseMatch(search = as.vector(top10$gene),
                                match = rownames(single_cell))
# Draw heatmap
heatmap_plot = DoHeatmap(object = single_cell,
                         features = formated_extra_gene,
                         group.by = "seurat_clusters",
                         group.bar = T, size = 2) +
  theme(axis.text.y = element_text(size = 4))

# Save heatmap
ggsave("B_results_resolution1.2/top10_marker_of_each_cluster_heatmap.pdf", plot = heatmap_plot)