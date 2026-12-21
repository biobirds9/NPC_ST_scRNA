library(Seurat)
options(Seurat.object.assay.version = 'v3')
library(infercnv)
library(stringr)
options(scipen = 100)

# Load data
seurat_object <- readRDS('epi_gse150430_for_infercnv.rds')
dir.create("InferCNV_subcluster_adjust")

counts <- as.matrix(GetAssayData(seurat_object, layer = 'counts'))
# head(counts, 1)

seurat_object$anno = NA
for (i in 1:length(seurat_object$celltype)) {
  if (seurat_object$celltype[i] == "Epithelial cells") {
    seurat_object$anno[i] = seurat_object$seurat_clusters_adj[i]
  } else {
    seurat_object$anno[i] = seurat_object$celltype[i]
  }
}

# seurat_object$anno[which(str_detect(seurat_object$group, "iNPC"))] <- "iNPC"
# seurat_object$anno[which(str_detect(seurat_object$group, "rNPC"))] <- "rNPC"
# seurat_object$anno[which(str_detect(seurat_object$seurat_clusters, "2"))] <- "C2"

# seurat_object$anno = factor(seurat_object$anno, levels = c("Normal Epithelial cells", "C2", "iNPC", "rNPC"))
table(seurat_object$anno)

cellAnnota <- subset(seurat_object@meta.data, select = c('anno'))
write.table(cellAnnota, file = 'groupFiles.txt', sep = '\t', quote = F, col.names = FALSE)

# celltype_info = seurat_object@meta.data
# celltype_info$barcode = row.names(celltype_info)
# celltype_info = celltype_info[, c("barcode", "celltype")]
# head(celltype_info, 10)
# write.table(celltype_info, "./celltype_info.txt", sep = "\t", quote = F)

infercnv_obj = CreateInfercnvObject(raw_counts_matrix = counts,
                                    annotations_file = "./groupFiles.txt",
                                    delim = "\t",
                                    gene_order_file = "./geneLocate.txt",
                                    ref_group_names = c("Normal Epithelial cells"))

infercnv_obj = infercnv::run(infercnv_obj, cutoff = 0.1, out_dir = "./InferCNV_subcluster_adjust",
                             cluster_by_groups = T, analysis_mode = "subclusters",
                             hclust_method = "ward.D2", plot_steps = F,
                             denoise = T, HMM = T,
                             write_expr_matrix = T, num_threads = 24)

infercnv_obj_medianfiltered = infercnv::apply_median_filtering(infercnv_obj)

infercnv::plot_cnv(infercnv_obj_medianfiltered,
                   out_dir = './InferCNV_subcluster_adjust',
                   output_filename = 'infercnv.median_filtered',
                   x.range = "auto",
                   x.center = 1,
                   title = "infercnv",
                   color_safe_pal = FALSE)