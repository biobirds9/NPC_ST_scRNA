library(CellChat)
library(ggalluvial)
library(ggplot2)
library(patchwork)
library(NMF)
library(ComplexHeatmap)
library(igraph)
library(Seurat)
library(svglite)

# Load data; split by group, run CellChat separately, then merge for comparison
single_cell <- readRDS("single_cell_celltype_anno.rds")
table(single_cell$subcelltype)
single_cell = subset(single_cell, subset = subcelltype_second != "NO")
table(single_cell$subcelltype)

iNPC <- subset(single_cell, group == "iNPC")
table(iNPC$subcelltype)
rNPC <- subset(single_cell, group == "rNPC")
table(rNPC$subcelltype)

# Create CellChat object for iNPC
cellchat <- createCellChat(iNPC@assays$RNA@data, meta = iNPC@meta.data, group.by = "subcelltype_second")
levels(cellchat@idents)
groupSize <- as.numeric(table(cellchat@idents))

CellChatDB <- CellChatDB.human  # import ligand-receptor database
# str(CellChatDB)
showDatabaseCategory(CellChatDB)
# CellChatDB.use <- subsetDB(CellChatDB, search = "Secreted Signaling")
cellchat@DB <- CellChatDB

cellchat <- subsetData(cellchat)
# Parallel computation using future; adjust workers according to your machine
future::plan("multisession", workers = 10)
options(future.globals.maxSize = 5000 * 1024^2)
cellchat <- identifyOverExpressedGenes(cellchat)
cellchat <- identifyOverExpressedInteractions(cellchat)

cellchat <- computeCommunProb(cellchat)
cellchat <- filterCommunication(cellchat, min.cells = 10)
cellchat <- computeCommunProbPathway(cellchat)
cellchat <- aggregateNet(cellchat)
cellchat <- netAnalysis_computeCentrality(cellchat, slot.name = "netP")
saveRDS(cellchat, file = "cellchat_iNPC.rds")

# Create CellChat object for rNPC
cellchat <- createCellChat(rNPC@assays$RNA@data, meta = rNPC@meta.data, group.by = "subcelltype_second")
levels(cellchat@idents)
groupSize <- as.numeric(table(cellchat@idents))
CellChatDB <- CellChatDB.human
cellchat@DB <- CellChatDB

cellchat <- subsetData(cellchat)
future::plan("multisession", workers = 10)
options(future.globals.maxSize = 5000 * 1024^2)
cellchat <- identifyOverExpressedGenes(cellchat)
cellchat <- identifyOverExpressedInteractions(cellchat)

cellchat <- computeCommunProb(cellchat)
cellchat <- filterCommunication(cellchat, min.cells = 10)
cellchat <- computeCommunProbPathway(cellchat)
cellchat <- aggregateNet(cellchat)
cellchat <- netAnalysis_computeCentrality(cellchat, slot.name = "netP")
saveRDS(cellchat, file = "cellchat_rNPC.rds")

# Merge CellChat objects
cellchat_iNPC <- readRDS("cellchat_iNPC.rds")
cellchat_rNPC <- readRDS("cellchat_rNPC.rds")
object.list <- list(iNPC = cellchat_iNPC, rNPC = cellchat_rNPC)
cellchat <- mergeCellChat(object.list, add.names = names(object.list))
cellchat

# Overview circle plots
weight.max <- getMaxWeight(object.list, attribute = c("idents", "count"))
par(mfrow = c(1, 2), xpd = TRUE)
for (i in 1:length(object.list)) {
  netVisual_circle(object.list[[i]]@net$count, weight.scale = T, label.edge = F,
                   edge.weight.max = weight.max[2], edge.width.max = 12,
                   title.name = paste0("Number of interactions - ", names(object.list)[i]))
}

weight.max <- getMaxWeight(object.list, attribute = c("idents", "weight"))
par(mfrow = c(1, 2), xpd = TRUE)
for (i in 1:length(object.list)) {
  netVisual_circle(object.list[[i]]@net$weight, weight.scale = T, label.edge = F,
                   edge.weight.max = weight.max[2], edge.width.max = 12,
                   title.name = paste0("Weight of interactions - ", names(object.list)[i]))
}

# Statistics of cell-cell communication and strength between the two groups
gg1 <- compareInteractions(cellchat, show.legend = F, group = c("iNPC", "rNPC"))
gg2 <- compareInteractions(cellchat, show.legend = F, group = c("iNPC", "rNPC"), measure = "weight")
gg1 + gg2
ggsave("1.pdf", plot = gg1)
ggsave("2.pdf", plot = gg2)

#### Differences in interaction number/strength between cell populations
par(mfrow = c(1, 2), xpd = TRUE)
# Network plots
netVisual_diffInteraction(cellchat, weight.scale = T, comparison = c("iNPC", "rNPC"))
netVisual_diffInteraction(cellchat, weight.scale = T, measure = "weight", comparison = c("iNPC", "rNPC"))
# Heatmaps
gg3 <- netVisual_heatmap(cellchat, comparison = c(1, 2))
gg4 <- netVisual_heatmap(cellchat, measure = "weight", comparison = c(1, 2))
gg3 + gg4
ggsave("3.pdf", plot = gg3)
ggsave("4.pdf", plot = gg4)

#### Compare overall information flow of signaling pathways
rankNet(cellchat, mode = "comparison", stacked = T, do.stat = TRUE, comparison = c(1, 2))
rankNet(cellchat, mode = "comparison", stacked = F, do.stat = TRUE, comparison = c(1, 2))

### Compare outgoing/incoming signaling associated with each cell population
i = 1
pathway.union <- union(object.list[[i]]@netP$pathways, object.list[[i+1]]@netP$pathways)
ht1 = netAnalysis_signalingRole_heatmap(object.list[[i]], pattern = "outgoing",
                                        signaling = pathway.union, title = names(object.list)[i],
                                        width = 5, height = 6)
ht2 = netAnalysis_signalingRole_heatmap(object.list[[i+1]], pattern = "outgoing",
                                        signaling = pathway.union, title = names(object.list)[i+1],
                                        width = 5, height = 6)
draw(ht1 + ht2, ht_gap = unit(0.5, "cm"))

### Identify upregulated/downregulated ligand-receptor pairs
netVisual_bubble(cellchat, sources.use = 4, targets.use = c(5:11), comparison = c(1, 2),
                 max.dataset = 2, title.name = "Increased signaling", angle.x = 45, remove.isolate = T)
netVisual_bubble(cellchat, sources.use = 4, targets.use = c(5:11), comparison = c(1, 2),
                 max.dataset = 1, title.name = "Decreased signaling", angle.x = 45, remove.isolate = T)

mat = cellchat@net$count
par(mfrow = c(3, 4), xpd = TRUE)
for (i in 1:nrow(mat)) {
  mat2 = matrix(0, nrow = nrow(mat), ncol = ncol(mat), dimnames = dimnames(mat))
  mat2[i, ] = mat[i, ]
  netVisual_circle(mat2, vertex.weight = groupSize, weight.scale = T,
                   title.name = paste0("Number of interactions - ", names(object.list)[i]),
                   edge.weight.max = max(mat), title.name = rownames(mat)[i])
}

mat = cellchat@net$weight
par(mfrow = c(3, 4), xpd = TRUE)
for (i in 1:nrow(mat)) {
  mat2 = matrix(0, nrow = nrow(mat), ncol = ncol(mat), dimnames = dimnames(mat))
  mat2[i, ] = mat[i, ]
  netVisual_circle(mat2, vertex.weight = groupSize, weight.scale = T,
                   title.name = paste0("Weight of interactions - ", names(object.list)[i]),
                   edge.weight.max = max(mat), title.name = rownames(mat)[i])
}

# Heatmap for a specific pathway
pathways.show <- c("MHC-I")
par(mfrow = c(1, 2), xpd = TRUE)
ht <- list()
for (i in 1:length(object.list)) {
  ht[[i]] <- netVisual_heatmap(object.list[[i]],
                               signaling = pathways.show,
                               color.heatmap = "Reds",
                               title.name = paste(pathways.show, "signaling ", names(object.list)[i]))
}
ComplexHeatmap::draw(ht[[1]] + ht[[2]], ht_gap = unit(0.5, "cm"))