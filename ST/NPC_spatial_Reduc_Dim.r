library(Seurat)
library(hdf5r)
library(ggplot2)
library(patchwork)
library(data.table)
library(harmony)

# Color palette
my_palette = c(
  "#7fc97f","#beaed4","#fdc086","#386cb0","#f0027f","#a34e3b","#666666","#1b9e77","#d95f02","#7570b3",
  "#d01b2a","#43acde","#efbd25","#492d73","#cd4275","#2f8400","#d9d73b","#aed4ff","#ecb9e5","#813139",
  "#743fd2","#434b7e","#e6908e","#214a00","#ef6100","#7d9974","#e63c66","#cf48c7","#ffe40a","#a76e93",
  "#d9874a","#adc64a","#5466df","#d544a1","#54d665","#5e99c7","#006874","#d2ad2c","#b5d7a5","#9e8442",
  "#4e1737","#e482a7","#6f451d","#2ccfe4","#ae6174","#a666be","#a32b2b","#ffff99","#3fdacb","#bf5b17")

NPC = readRDS("NPC_original.rds")
NPC = subset(NPC, subset = orig.ident != "N83")
saveRDS(NPC, "./NPC_original.rds")
table(NPC$orig.ident)
write.csv(NPC@meta.data, "metadata_original.csv")

dir.create("./QC", recursive = T)

# Violin plot of nCount_Spatial
p1 = VlnPlot(NPC, features = c("nCount_Spatial"), pt.size = 0.1) + NoLegend()
p1
ggsave("./QC/nCount_Spatial_Vlnplot.pdf", plot = p1, device = "pdf", width = 8, height = 8)

# Spatial plot of nCount_Spatial
p2 = SpatialPlot(NPC, ncol = 3, features = "nCount_Spatial", alpha = 1)
p2
ggsave("./QC/nCount_Spatial_spatial.pdf", plot = p2, device = "pdf", width = 80, height = 60, limitsize = FALSE)

# Violin plot of nFeature_Spatial
p1 = VlnPlot(NPC, features = c("nFeature_Spatial"), pt.size = 0.1) + NoLegend()
p1
ggsave("./QC/nFeature_Spatial_Vlnplot.pdf", plot = p1, device = "pdf", width = 8, height = 8)

# Spatial plot of nFeature_Spatial
p2 = SpatialPlot(NPC, ncol = 3, features = "nFeature_Spatial", alpha = 1)
p2
ggsave("./QC/nFeature_Spatial_spatial.pdf", plot = p2, device = "pdf",
       width = 80, height = 60, limitsize = FALSE)

dir.create("NPC_resolution0.3_harmony_before")

NPC = SCTransform(NPC, assay = "Spatial", method = "glmGamPoi", vars.to.regress = "percent.mt",
                  variable.features.n = 3000, verbose = TRUE, return.only.var.genes = FALSE)

NPC = RunPCA(NPC, assay = "SCT", features = VariableFeatures(NPC))

# Plot PCA and elbow plot
p1 = DimPlot(NPC, reduction = "pca", group.by = "orig.ident")
p2 = ElbowPlot(NPC, ndims = 50, reduction = "pca")
p3 = wrap_plots(p1, p2)
ggsave("./NPC_resolution0.3_harmony_before/RunPCA_harmony_before.pdf", plot = p3,
       device = "pdf", width = 16, height = 12, dpi = 300)

# FindNeighbors: compute similarity/distance between cells
NPC = FindNeighbors(NPC, reduction = "pca", dims = 1:30, features = VariableFeatures(NPC))

NPC = FindClusters(NPC, verbose = TRUE, resolution = 0.3)

NPC = RunUMAP(NPC, reduction = "pca", dims = 1:30)

table(NPC@meta.data$seurat_clusters)

########################################### Data visualization ###########################################
# UMAP colored by cluster
p1 = DimPlot(NPC, reduction = "umap", label = TRUE)
ggsave("./NPC_resolution0.3_harmony_before/UMAP_cluster.pdf", plot = p1, device = "pdf",
       width = 8, height = 8)

# UMAP colored by sample
p1 = DimPlot(NPC, reduction = "umap",
             group.by = "orig.ident",
             label = TRUE)
ggsave("./NPC_resolution0.3_harmony_before/UMAP_sample.pdf", plot = p1, device = "pdf",
       width = 8, height = 8)

# Spatial distribution of clusters
p2 = SpatialPlot(NPC, ncol = 4, group.by = "seurat_clusters", pt.size.factor = 1.6)
ggsave("./NPC_resolution0.3_harmony_before/cluster_spatial.pdf", plot = p2, device = "pdf",
       width = 80, height = 60, limitsize = FALSE)

# Save data
saveRDS(NPC, "./NPC_clustering_resolution_0.3_harmony_before.rds")