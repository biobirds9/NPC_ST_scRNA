library(spacexr)
library(Matrix)
library(Seurat)
library(ggplot2)
library(ggsci)
library(doParallel)

# ----- Spatial data --------------------------
# Read spatial data
stRNA = readRDS('N76.rds')

myRCTD <- readRDS('./RCTD_results/myRCTD_visium_full.rds')

# Deconvolution results
barcodes <- colnames(myRCTD@spatialRNA@counts)
weights <- myRCTD@results$weights
norm_weights <- normalize_weights(weights)
cell_types <- c('Denate', 'Neurogenesis', 'Cajal_Retzius')
head(norm_weights)

# Plot Dentate weights
# p <- plot_puck_continuous(myRCTD@spatialRNA, barcodes, norm_weights[,'Denate'], ylimit = c(0,0.5),
#                           title ='plot of Dentate weights', size=4.5, alpha=0.8)
# ggsave("./RCTD_results/Spaital_weights.pdf", width=8, height=6, plot=p, bg="white")

library(STdeconvolve)
library(ggplot2)
library(ggsci)
packageVersion("STdeconvolve")

m <- as.matrix(norm_weights)

# Get coordinate information
coords <- GetTissueCoordinates(stRNA,
                               cols = c("row", "col"),
                               scale = NULL)
colnames(coords) = c('x', 'y')
head(coords)
p <- coords

plt <- vizAllTopics(theta = m,
                    pos = p,
                    topicOrder = seq(ncol(m)),
                    topicCols = rainbow(ncol(m)),
                    groups = NA,
                    group_cols = NA,
                    r = 0.7,  # size of scatterpies; adjust depending on the coordinates of the pixels
                    lwd = 0.1,
                    showLegend = TRUE,
                    plotTitle = "scatterpies")
plt
ggsave("./RCTD_results/scatterpies.pdf", width = 18, height = 12, plot = plt, bg = "white")

## function returns a `ggplot2` object, so other aesthetics can be added on:
plt <- plt + ggplot2::guides(fill = ggplot2::guide_legend(ncol = 1))
plt
ggsave("./RCTD_results/Spaital_scatterpies.pdf", width = 18, height = 12, plot = plt, bg = "white")