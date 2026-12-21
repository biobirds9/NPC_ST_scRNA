library(Seurat)
library(ggplot2)
library(tidyverse)
library(ggpubr)
library(stringr)

obs <- read.table("CytoTRACE_plot_table.txt", header = T, check.names = F)

# Epithelial cell Seurat object
Epithelial_cell <- readRDS('Epithelial_cell_seurat_reduction_resolution0.2.rds')

metadata = Epithelial_cell@meta.data
metadata$barcode = row.names(metadata)
obs$barcode = row.names(obs)
metadata = merge(metadata, obs, by = "barcode")

# Extract meta information: group, seurat_clusters, CytoTRACE
metadata_anno <- subset(metadata, select = c("barcode", "group", "seurat_clusters", "CytoTRACE"))
row.names(metadata_anno) = metadata_anno$barcode
metadata_anno$anno = NA
metadata_anno$anno[which(str_detect(metadata_anno$group, "iNPC"))] <- "iNPC"
metadata_anno$anno[which(str_detect(metadata_anno$group, "rNPC"))] <- "rNPC"
metadata_anno$anno[which(str_detect(metadata_anno$seurat_clusters, "2"))] <- "C2"
metadata_anno$anno = factor(metadata_anno$anno, levels = c("C2", "iNPC", "rNPC"))
metadata_anno$seurat_clusters = factor(metadata_anno$seurat_clusters,
                                       levels = c("2", "6", "0", "3", "5", "1", "4", "7"))

medians <- metadata_anno %>%
  group_by(seurat_clusters) %>%
  summarise(CytoTRACE2_median_per_pheno = median(CytoTRACE, na.rm = TRUE)) %>%
  arrange(desc(CytoTRACE2_median_per_pheno))

# Join the median scores back to the original dataframe for coloring
metadata_anno <- metadata_anno %>%
  inner_join(medians, by = "seurat_clusters")

# Order clusters by median CytoTRACE score for plotting
metadata_anno$seurat_clusters <- factor(metadata_anno$seurat_clusters, levels = medians$seurat_clusters)

# Boxplot of CytoTRACE scores by cluster
ggboxplot(metadata_anno, "seurat_clusters", "CytoTRACE", fill = "seurat_clusters",
          bxp.errorbar = T) +
  scale_fill_manual(values = c("#5E4FA2", "#48A0B2", "#A1D9A4", "#EDEC6C",
                               "#FEDD63", "#FBA45C", "#E25249", "#9E0142"))

# Boxplot of CytoTRACE scores by group
ggboxplot(metadata_anno, "anno", "CytoTRACE", fill = "anno",
          bxp.errorbar = T) +
  scale_fill_manual(values = c("#fdc086", "#7fc97f", "#beaed4"))

# Boxplot of CytoTRACE scores by group with pairwise statistics
my_comparisons <- list(c("C2", "iNPC"), c("C2", "rNPC"), c("iNPC", "rNPC"))

ggboxplot(metadata_anno, "anno", "CytoTRACE", fill = "anno",
          bxp.errorbar = T) +
  stat_compare_means(comparisons = my_comparisons, label.y = c(1.0, 1.1, 1.2),
                     method = "t.test", label = "p.signif") +
  scale_fill_manual(values = c("#fdc086", "#7fc97f", "#beaed4"))
# Overall p value (optional)
# stat_compare_means(label.y = 1.8, method = "t.test", label = "p.signif") +