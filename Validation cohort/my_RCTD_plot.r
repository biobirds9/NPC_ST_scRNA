library(spacexr)
library(Matrix)
library(Seurat)
library(ggplot2)
library(ggsci)
library(doParallel)

# ----- Spatial data -----
stRNA <- readRDS('HRR2184183.rds')

myRCTD <- readRDS('RCTD_results/HRR2184183/myRCTD_visium_full.rds')

weights <- myRCTD@results$weights
norm_weights <- normalize_weights(weights)
m <- as.matrix(norm_weights)

# Check actual column names
colnames(m)

# ----- Coordinates -----
coords <- GetTissueCoordinates(stRNA, cols = c("row", "col"), scale = NULL)
colnames(coords) <- c('x', 'y')
p <- coords

# ----- Custom colors mapped to full cell type names -----
color_map <- c(
  "B cells"            = "#DE6F8E",
  "Endothelial cells"  = "#828384",
  "Epithelial cells"   = "#08A569",
  "Fibroblasts"        = "#AFD0ED",
  "Mast cells"         = "#000000",
  "Myeloid cells"      = "#EE914F",
  "Neutrophil"         = "#7F5D26",
  "NK cells"           = "#733A61",
  "Plasma cells"       = "#F9B4C2",
  "T cells"            = "#4C9DCD"
)

# Align colors to the column order of m
topic_cols <- color_map[colnames(m)]

if (any(is.na(topic_cols))) {
  warning("No color mapped for: ",
          paste(colnames(m)[is.na(topic_cols)], collapse = ", "))
}

library(STdeconvolve)

plt <- vizAllTopics(
  theta = m,
  pos = p,
  topicOrder = seq(ncol(m)),
  topicCols = topic_cols,
  groups = NA,
  group_cols = NA,
  r = 0.7,
  lwd = 0.1,
  showLegend = TRUE,
  plotTitle = "scatterpies"
)

plt <- plt + ggplot2::guides(fill = ggplot2::guide_legend(ncol = 1))
ggsave("RCTD_results/HRR2184183/HRR2184183_Spaital_scatterpies.pdf",
       width = 24, height = 12, plot = plt, bg = "white")