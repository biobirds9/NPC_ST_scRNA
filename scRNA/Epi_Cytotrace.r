library(Seurat)
library(dplyr)
library(ggplot2)
library(readr)
library(CytoTRACE)

# Load data
seurat_object <- readRDS('Epithelial_cell_seurat_reduction_resolution0.2.rds')

# Extract phenotype
phenotype <- seurat_object$seurat_clusters
phenotype = as.character(phenotype)
names(phenotype) <- rownames(seurat_object@meta.data)

# Extract expression matrix
counts <- as.matrix(seurat_object@assays$RNA@counts)

dir.create("CytoTRACE_resolution0.2_cluster")

results <- CytoTRACE(mat = counts, ncores = 5)
plotCytoGenes(results, numOfGenes = 10, outputDir = "./CytoTRACE_resolution0.2_cluster/")

plotCytoTRACE(results, phenotype = phenotype, gene = "TOP2A", outputDir = "./CytoTRACE_resolution0.2_cluster/")

# Map differentiation scores onto UMAP coordinates
emb <- seurat_object@reductions[["umap"]]@cell.embeddings
plotCytoTRACE(results,
              phenotype = phenotype,  # cell type annotation
              emb = emb,
              outputDir = "./CytoTRACE_resolution0.2_cluster/")