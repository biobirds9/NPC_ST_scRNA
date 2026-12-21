library(spacexr)
library(Matrix)
library(Seurat)
library(ggplot2)
library(ggsci)
library(doParallel)

# Prepare scRNA-seq reference
scRNA <- readRDS("single_cell_celltype_anno.rds")
sc_counts <- scRNA[['RNA']]@counts

sc_nUMI = colSums(sc_counts)  # optional
cellType = data.frame(barcode = colnames(scRNA),
                      celltype = scRNA$celltype)
names(cellType) = c('barcode', 'cell_type')

# Create cell_types named list
cell_types = cellType$cell_type
names(cell_types) <- cellType$barcode
# Convert to factor data type
cell_types = as.factor(cell_types)

## Construct reference scRNA
reference = Reference(sc_counts, cell_types, sc_nUMI)

# ----- Spatial data --------------------------
# Read spatial data
stRNA = readRDS('HRR2184173.rds')

# Get coordinate information
coords <- GetTissueCoordinates(stRNA,
                               cols = c("row", "col"),
                               scale = NULL)
# stRNA@images$spatial@coordinates[c(2,3)]
# Two ways to extract coordinates
colnames(coords) = c('xcoord', 'ycoord')

# Spatial expression matrix
sp_counts <- stRNA[['Spatial']]@counts

# nUMI
sp_nUMI <- colSums(sp_counts)

# Construct spatial object
puck <- SpatialRNA(coords,  # coordinates
                   sp_counts,  # counts
                   sp_nUMI)

myRCTD <- create.RCTD(puck, reference, max_cores = 8)
myRCTD <- run.RCTD(myRCTD, doublet_mode = 'full')
# dir.create("./RCTD_results")
dir.create("./RCTD_results/HRR2184173")
saveRDS(myRCTD, './RCTD_results/HRR2184173/myRCTD_visium_full.rds')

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

## function returns a `ggplot2` object, so other aesthetics can be added on:
plt <- plt + ggplot2::guides(fill = ggplot2::guide_legend(ncol = 1))
ggsave("./RCTD_results/HRR2184173/Spaital_scatterpies.pdf", width = 18, height = 12, plot = plt, bg = "white")