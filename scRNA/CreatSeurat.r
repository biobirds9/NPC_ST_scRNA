library(Seurat)
library(ggplot2)
library(stringr)
library(tidyr)

# Data paths
dir = c('F:/NPC_sc_sp/sc/cellranger_count/CN-1/filtered_feature_bc_matrix',
        'F:/NPC_sc_sp/sc/cellranger_count/FPN-2-1/filtered_feature_bc_matrix',
        'F:/NPC_sc_sp/sc/cellranger_count/FPN-4-1/filtered_feature_bc_matrix',
        'F:/NPC_sc_sp/sc/cellranger_count/FPN-5-1/filtered_feature_bc_matrix',
        'F:/NPC_sc_sp/sc/cellranger_count/N129/filtered_feature_bc_matrix',
        'F:/NPC_sc_sp/sc/cellranger_count/PN-1/filtered_feature_bc_matrix',
        'F:/NPC_sc_sp/sc/cellranger_count/PN-2/filtered_feature_bc_matrix',
        'F:/NPC_sc_sp/sc/cellranger_count/RN-1/filtered_feature_bc_matrix',
        'F:/NPC_sc_sp/sc/cellranger_count/RN-2/filtered_feature_bc_matrix',
        'F:/NPC_sc_sp/sc/cellranger_count/RN-4/filtered_feature_bc_matrix',
        'F:/NPC_sc_sp/sc/cellranger_count/rp-2-1/filtered_feature_bc_matrix',
        'F:/NPC_sc_sp/sc/cellranger_count/rp-4-1/filtered_feature_bc_matrix',
        'F:/NPC_sc_sp/sc/cellranger_count/rp-14-1N/filtered_feature_bc_matrix',
        'F:/GSE150825/GSM4559280/filtered_feature_bc_matrix',
        'F:/GSE150825/GSM4559281/filtered_feature_bc_matrix',
        'F:/GSE150825/GSM4586332/filtered_feature_bc_matrix',
        'F:/GSE150825/GSM4586333/filtered_feature_bc_matrix',
        'F:/GSE150825/GSM4586334/filtered_feature_bc_matrix',
        'F:/GSE150825/GSM4586335/filtered_feature_bc_matrix',
        'F:/GSE150825/GSM4586336/filtered_feature_bc_matrix',
        'F:/GSE150825/GSM4586337/filtered_feature_bc_matrix',
        'F:/GSE150825/GSM4586339/filtered_feature_bc_matrix',
        'F:/GSE150825/GSM4603512/filtered_feature_bc_matrix',
        'F:/GSE150825/GSM4603513/filtered_feature_bc_matrix')

names(dir) = c('CN-1','FPN-2-1','FPN-4-1','FPN-5-1',
               'N129','PN-1','PN-2','RN-1','RN-2',
               'RN-4','rp-2-1','rp-4-1','rp-14-1N',
               'GSM4559280','GSM4559281','GSM4586332','GSM4586333',
               'GSM4586334','GSM4586335','GSM4586336','GSM4586337',
               'GSM4586339','GSM4603512','GSM4603513')

# Import data
countMatrix = Read10X(data.dir = dir)

# Create Seurat object, extract transcriptome data only
if(class(countMatrix) == 'list')  # returns a list
{
  single_cell = CreateSeuratObject(countMatrix[['Gene Expression']])
}else{          # returns dgCMatrix
  single_cell = CreateSeuratObject(counts = countMatrix)
}

# Calculate mitochondrial percentage
single_cell[["percent.mt"]] = PercentageFeatureSet(single_cell, pattern = "^MT-")

scrublet_score <- read.csv("scrublet_score_all.csv", header = T)
# scrublet_score      rownames
rownames(scrublet_score) <- NULL
# Convert a column to rownames
scrublet_score <- scrublet_score %>% tibble::column_to_rownames("barcode")
single_cell <- AddMetaData(single_cell, scrublet_score)

single_cell$group <- NA
single_cell$group[which(str_detect(single_cell$orig.ident, "PN-1"))] <- "iNPC"
single_cell$group[which(str_detect(single_cell$orig.ident, "PN-2"))] <- "iNPC"

single_cell$group[which(str_detect(single_cell$orig.ident, "GSM4559280"))] <- "iNPC"
single_cell$group[which(str_detect(single_cell$orig.ident, "GSM4559281"))] <- "iNPC"
single_cell$group[which(str_detect(single_cell$orig.ident, "GSM4586332"))] <- "iNPC"
single_cell$group[which(str_detect(single_cell$orig.ident, "GSM4586333"))] <- "iNPC"
single_cell$group[which(str_detect(single_cell$orig.ident, "GSM4586334"))] <- "iNPC"
single_cell$group[which(str_detect(single_cell$orig.ident, "GSM4586335"))] <- "iNPC"
single_cell$group[which(str_detect(single_cell$orig.ident, "GSM4586336"))] <- "iNPC"
single_cell$group[which(str_detect(single_cell$orig.ident, "GSM4586337"))] <- "iNPC"
single_cell$group[which(str_detect(single_cell$orig.ident, "GSM4586339"))] <- "iNPC"
single_cell$group[which(str_detect(single_cell$orig.ident, "GSM4603512"))] <- "iNPC"
single_cell$group[which(str_detect(single_cell$orig.ident, "GSM4603513"))] <- "iNPC"

single_cell$group[which(str_detect(single_cell$orig.ident, "CN-1"))] <- "rNPC"
single_cell$group[which(str_detect(single_cell$orig.ident, "FPN-2-1"))] <- "rNPC"
single_cell$group[which(str_detect(single_cell$orig.ident, "FPN-4-1"))] <- "rNPC"
single_cell$group[which(str_detect(single_cell$orig.ident, "FPN-5-1"))] <- "rNPC"
single_cell$group[which(str_detect(single_cell$orig.ident, "N129"))] <- "rNPC"
single_cell$group[which(str_detect(single_cell$orig.ident, "RN-1"))] <- "rNPC"
single_cell$group[which(str_detect(single_cell$orig.ident, "RN-2"))] <- "rNPC"
single_cell$group[which(str_detect(single_cell$orig.ident, "RN-4"))] <- "rNPC"
single_cell$group[which(str_detect(single_cell$orig.ident, "rp-2-1"))] <- "rNPC"
single_cell$group[which(str_detect(single_cell$orig.ident, "rp-4-1"))] <- "rNPC"
single_cell$group[which(str_detect(single_cell$orig.ident, "rp-14-1N"))] <- "rNPC"

write.csv(single_cell@meta.data, "metadata_original.csv")

saveRDS(single_cell, 'single_cell_seurat_original.rds')