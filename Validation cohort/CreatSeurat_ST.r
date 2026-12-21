library(Seurat)
library(hdf5r)
library(ggplot2)
library(patchwork)
library(data.table)

# ======== 1. Load one sample ========
N76 <- Seurat::Load10X_Spatial(data.dir = './HRR2184183_count/outs',
                               filename = 'filtered_feature_bc_matrix.h5',
                               assay = 'Spatial',
                               slice = 'HRR2184183')

N76@project.name <- "HRR2184183"
Idents(N76) <- "HRR2184183"
N76@meta.data$orig.ident <- "HRR2184183"

# Coordinates are retrieved via GetTissueCoordinates() in Seurat v5.
# No need to write back to @coordinates.
coords <- GetTissueCoordinates(N76, image = "HRR2184183")
for (col in c("tissue", "row", "col", "imagerow", "imagecol")) {
  if (col %in% colnames(coords)) {
    coords[[col]] <- as.integer(coords[[col]])
  }
}

# Prefix barcodes with sample name
N76$Barcode <- row.names(N76@meta.data)
N76$Barcode <- paste(N76$orig.ident, N76$Barcode, sep = "_")
row.names(N76@meta.data) <- N76$Barcode

# ======== 2. Save rds ========
saveRDS(N76, "./HRR2184183.rds")