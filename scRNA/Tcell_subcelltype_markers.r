library(dplyr)
library(Seurat)
library(ggplot2)
library(stringr)
library(ggrepel)
library(ggpubr)
library(pheatmap)

Tcell = readRDS("T_cell_seurat_reduction_reduction1.2.rds")

marker = read.csv("Tcell_subcelltype_markers.csv")

# Split marker genes by subcelltype
select_genes_all = split(marker$gene, marker$subcelltype)

# Set cluster order
Tcell$seurat_clusters = factor(Tcell$seurat_clusters,
                               levels = c("9", "11", "16", "4", "5", "6", "14", "17", "13",
                                          "18", "2", "8", "7", "10", "1", "15", "12",
                                          "0", "3"))

# Dot plot of marker genes across clusters
pG <- DotPlot(Tcell, features = select_genes_all,
              assay = 'RNA', group.by = "seurat_clusters") +
  # coord_flip() +  # flip axes
  theme(panel.grid = element_blank(),
        axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
        axis.text.y = element_text(size = 8)) +  # axis labels
  labs(x = NULL, y = NULL) +
  scale_shape_manual(values = c(21, 21)) +
  guides(size = guide_legend("Percent Expressed")) +  # legend
  scale_color_gradientn(colours = c("#F8E7E2", "red"))  # color gradient

ggsave("T_results_resolution1.2/Tcell_dotplot.pdf", plot = pG)