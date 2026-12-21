library(Seurat)
library(hdf5r)
library(ggplot2)
library(patchwork)
library(data.table)

N76 = Seurat::Load10X_Spatial(data.dir = './N76',
                              filename = 'filtered_feature_bc_matrix.h5',
                              assay = 'Spatial',
                              slice = 'N76')

N76@project.name = "N76"
Idents(N76) = "N76"
N76@meta.data$orig.ident = "N76"

for (i in c("N76")){
  N76@images[[i]]@coordinates[["tissue"]] = as.integer(N76@images[[i]]@coordinates[["tissue"]])
  N76@images[[i]]@coordinates[["row"]] = as.integer(N76@images[[i]]@coordinates[["row"]])
  N76@images[[i]]@coordinates[["col"]] = as.integer(N76@images[[i]]@coordinates[["col"]])
  N76@images[[i]]@coordinates[["imagerow"]] = as.integer(N76@images[[i]]@coordinates[["imagerow"]])
  N76@images[[i]]@coordinates[["imagecol"]] = as.integer(N76@images[[i]]@coordinates[["imagecol"]])
}
N76$Barcode = row.names(N76@meta.data)
N76$Barcode = paste(N76$orig.ident, N76$Barcode, sep = "_")
row.names(N76@meta.data) = N76$Barcode

N80 = Seurat::Load10X_Spatial(data.dir = './N80',
                              filename = 'filtered_feature_bc_matrix.h5',
                              assay = 'Spatial',
                              slice = 'N80')
N80@project.name = "N80"
Idents(N80) = "N80"
N80$orig.ident = "N80"
for (i in c("N80")){
  N80@images[[i]]@coordinates[["tissue"]] = as.integer(N80@images[[i]]@coordinates[["tissue"]])
  N80@images[[i]]@coordinates[["row"]] = as.integer(N80@images[[i]]@coordinates[["row"]])
  N80@images[[i]]@coordinates[["col"]] = as.integer(N80@images[[i]]@coordinates[["col"]])
  N80@images[[i]]@coordinates[["imagerow"]] = as.integer(N80@images[[i]]@coordinates[["imagerow"]])
  N80@images[[i]]@coordinates[["imagecol"]] = as.integer(N80@images[[i]]@coordinates[["imagecol"]])
}
N80$Barcode = row.names(N80@meta.data)
N80$Barcode = paste(N80$orig.ident, N80$Barcode, sep = "_")
row.names(N80@meta.data) = N80$Barcode

N82 = Seurat::Load10X_Spatial(data.dir = './N82',
                              filename = 'filtered_feature_bc_matrix.h5',
                              assay = 'Spatial',
                              slice = 'N82')
N82@project.name = "N82"
Idents(N82) = "N82"
N82$orig.ident = "N82"
for (i in c("N82")){
  N82@images[[i]]@coordinates[["tissue"]] = as.integer(N82@images[[i]]@coordinates[["tissue"]])
  N82@images[[i]]@coordinates[["row"]] = as.integer(N82@images[[i]]@coordinates[["row"]])
  N82@images[[i]]@coordinates[["col"]] = as.integer(N82@images[[i]]@coordinates[["col"]])
  N82@images[[i]]@coordinates[["imagerow"]] = as.integer(N82@images[[i]]@coordinates[["imagerow"]])
  N82@images[[i]]@coordinates[["imagecol"]] = as.integer(N82@images[[i]]@coordinates[["imagecol"]])
}
N82$Barcode = row.names(N82@meta.data)
N82$Barcode = paste(N82$orig.ident, N82$Barcode, sep = "_")
row.names(N82@meta.data) = N82$Barcode

N83 = Seurat::Load10X_Spatial(data.dir = './N83',
                              filename = 'filtered_feature_bc_matrix.h5',
                              assay = 'Spatial',
                              slice = 'N83')
N83@project.name = "N83"
Idents(N83) = "N83"
N83$orig.ident = "N83"
for (i in c("N83")){
  N83@images[[i]]@coordinates[["tissue"]] = as.integer(N83@images[[i]]@coordinates[["tissue"]])
  N83@images[[i]]@coordinates[["row"]] = as.integer(N83@images[[i]]@coordinates[["row"]])
  N83@images[[i]]@coordinates[["col"]] = as.integer(N83@images[[i]]@coordinates[["col"]])
  N83@images[[i]]@coordinates[["imagerow"]] = as.integer(N83@images[[i]]@coordinates[["imagerow"]])
  N83@images[[i]]@coordinates[["imagecol"]] = as.integer(N83@images[[i]]@coordinates[["imagecol"]])
}
N83$Barcode = row.names(N83@meta.data)
N83$Barcode = paste(N83$orig.ident, N83$Barcode, sep = "_")
row.names(N83@meta.data) = N83$Barcode

NK5 = Seurat::Load10X_Spatial(data.dir = './NK5',
                              filename = 'filtered_feature_bc_matrix.h5',
                              assay = 'Spatial',
                              slice = 'NK5')
NK5@project.name = "NK5"
Idents(NK5) = "NK5"
NK5$orig.ident = "NK5"
for (i in c("NK5")){
  NK5@images[[i]]@coordinates[["tissue"]] = as.integer(NK5@images[[i]]@coordinates[["tissue"]])
  NK5@images[[i]]@coordinates[["row"]] = as.integer(NK5@images[[i]]@coordinates[["row"]])
  NK5@images[[i]]@coordinates[["col"]] = as.integer(NK5@images[[i]]@coordinates[["col"]])
  NK5@images[[i]]@coordinates[["imagerow"]] = as.integer(NK5@images[[i]]@coordinates[["imagerow"]])
  NK5@images[[i]]@coordinates[["imagecol"]] = as.integer(NK5@images[[i]]@coordinates[["imagecol"]])
}
NK5$Barcode = row.names(NK5@meta.data)
NK5$Barcode = paste(NK5$orig.ident, NK5$Barcode, sep = "_")
row.names(NK5@meta.data) = NK5$Barcode

NK6 = Seurat::Load10X_Spatial(data.dir = './NK6',
                              filename = 'filtered_feature_bc_matrix.h5',
                              assay = 'Spatial',
                              slice = 'NK6')
NK6@project.name = "NK6"
Idents(NK6) = "NK6"
NK6$orig.ident = "NK6"
for (i in c("NK6")){
  NK6@images[[i]]@coordinates[["tissue"]] = as.integer(NK6@images[[i]]@coordinates[["tissue"]])
  NK6@images[[i]]@coordinates[["row"]] = as.integer(NK6@images[[i]]@coordinates[["row"]])
  NK6@images[[i]]@coordinates[["col"]] = as.integer(NK6@images[[i]]@coordinates[["col"]])
  NK6@images[[i]]@coordinates[["imagerow"]] = as.integer(NK6@images[[i]]@coordinates[["imagerow"]])
  NK6@images[[i]]@coordinates[["imagecol"]] = as.integer(NK6@images[[i]]@coordinates[["imagecol"]])
}
NK6$Barcode = row.names(NK6@meta.data)
NK6$Barcode = paste(NK6$orig.ident, NK6$Barcode, sep = "_")
row.names(NK6@meta.data) = NK6$Barcode

NK7 = Seurat::Load10X_Spatial(data.dir = './NK7',
                              filename = 'filtered_feature_bc_matrix.h5',
                              assay = 'Spatial',
                              slice = 'NK7')
NK7@project.name = "NK7"
Idents(NK7) = "NK7"
NK7$orig.ident = "NK7"
for (i in c("NK7")){
  NK7@images[[i]]@coordinates[["tissue"]] = as.integer(NK7@images[[i]]@coordinates[["tissue"]])
  NK7@images[[i]]@coordinates[["row"]] = as.integer(NK7@images[[i]]@coordinates[["row"]])
  NK7@images[[i]]@coordinates[["col"]] = as.integer(NK7@images[[i]]@coordinates[["col"]])
  NK7@images[[i]]@coordinates[["imagerow"]] = as.integer(NK7@images[[i]]@coordinates[["imagerow"]])
  NK7@images[[i]]@coordinates[["imagecol"]] = as.integer(NK7@images[[i]]@coordinates[["imagecol"]])
}
NK7$Barcode = row.names(NK7@meta.data)
NK7$Barcode = paste(NK7$orig.ident, NK7$Barcode, sep = "_")
row.names(NK7@meta.data) = NK7$Barcode

NPC = merge(N76, y = c(N80, N82, N83, NK5, NK6, NK7))
table(NPC@meta.data$orig.ident)

NPC = PercentageFeatureSet(NPC, pattern = "^mt-", col.name = "percent.mt")

saveRDS(NPC, "./NPC.rds")

##########################################################################################################################################################

dir.create("./QC", recursive = T)

p1 = VlnPlot(NPC,
             features = c("nCount_Spatial"),
             pt.size = 0.1) + NoLegend()
p1
ggsave("./QC/nCount_Spatial_Vlnplot.pdf",
       plot = p1,
       device = "pdf",
       width = 8,
       height = 8)

p2 = SpatialPlot(NPC,
                 ncol = 4,
                 features = "nCount_Spatial",
                 alpha = 1)
p2
ggsave("./QC/nCount_Spatial_spatial.pdf",
       plot = p2,
       device = "pdf",
       width = 80,
       height = 60,
       limitsize = FALSE)

p1 = VlnPlot(NPC,
             features = c("nFeature_Spatial"),
             pt.size = 0.1) + NoLegend()
p1
ggsave("./QC/nFeature_Spatial_Vlnplot.pdf",
       plot = p1,
       device = "pdf",
       width = 8,
       height = 8)

p2 = SpatialPlot(NPC,
                 ncol = 4,
                 features = "nFeature_Spatial",
                 alpha = 1)
p2
ggsave("./QC/nFeature_Spatial_spatial.pdf",
       plot = p2,
       device = "pdf",
       width = 80,
       height = 60,
       limitsize = FALSE)