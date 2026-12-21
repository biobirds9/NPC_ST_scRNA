library(CellChat)
library(ggalluvial)
library(ggplot2)
library(patchwork)
library(NMF)
library(ComplexHeatmap)
library(igraph)
library(Seurat)
library(svglite)

cellchat_iNPC <- readRDS("cellchat_iNPC.rds")
cellchat_rNPC <- readRDS("cellchat_rNPC.rds")
object.list <- list(iNPC = cellchat_iNPC, rNPC = cellchat_rNPC)
cellchat <- mergeCellChat(object.list, add.names = names(object.list))
cellchat

# Set factor levels for cell identities
cellchat@idents$iNPC = factor(cellchat@idents$iNPC,
                              levels = c("Epithelial cells", "DC", "Macrophage",
                                         "TCF7+pro-Tex", "ICOS+int-Tex", "ISG15+term-Tex"))

# Overview circle plots
weight.max <- getMaxWeight(object.list, attribute = c("idents", "count"))
par(mfrow = c(1, 2), xpd = TRUE)
for (i in 1:length(object.list)) {
  netVisual_circle(object.list[[i]]@net$count, weight.scale = T,
                   label.edge = F, edge.weight.max = weight.max[2],
                   edge.width.max = 12,
                   title.name = paste0("Number of interactions - ", names(object.list)[i]))
}

weight.max <- getMaxWeight(object.list, attribute = c("idents", "weight"))
par(mfrow = c(1, 2), xpd = TRUE)
for (i in 1:length(object.list)) {
  netVisual_circle(object.list[[i]]@net$weight, weight.scale = T, label.edge = F,
                   edge.weight.max = weight.max[2], edge.width.max = 12,
                   title.name = paste0("Weight of interactions - ", names(object.list)[i]))
}

dplyr::glimpse(cellchat)
## Merged contents: 'data.signaling', 'images', 'net', 'netP', 'meta', 'idents', 'var.features', 'DB', and 'LR'

p1 <- compareInteractions(cellchat, show.legend = F, group = c(1, 2))
p2 <- compareInteractions(cellchat, show.legend = F, group = c(1, 2), measure = "weight")
p1 + p2

par(mfrow = c(1, 2), xpd = TRUE)
netVisual_diffInteraction(cellchat, weight.scale = T)
netVisual_diffInteraction(cellchat, weight.scale = T, measure = "weight")

p3 <- netVisual_heatmap(cellchat, sources.use = c(1, 2, 3, 4), targets.use = c(5, 6, 7))
p4 <- netVisual_heatmap(cellchat, measure = "weight", sources.use = c(1, 2, 3, 4), targets.use = c(5, 6, 7))
p3 + p4

## Rank signaling pathways based on information flow or interaction count
p5 <- rankNet(cellchat, mode = "comparison", stacked = T, do.stat = TRUE)  # stacked
p6 <- rankNet(cellchat, mode = "comparison", stacked = F, do.stat = TRUE)  # unstacked
p5 + p6

i = 1
pathway.union <- union(object.list[[i]]@netP$pathways,
                       object.list[[i+1]]@netP$pathways)
pathway.union

ht1 = netAnalysis_signalingRole_heatmap(object.list[[i]],
                                        pattern = "outgoing",  # outgoing
                                        signaling = pathway.union,
                                        title = names(object.list)[i],
                                        width = 8,
                                        height = 16)
ht2 = netAnalysis_signalingRole_heatmap(object.list[[i+1]],
                                        pattern = "outgoing",  # outgoing
                                        signaling = pathway.union,
                                        title = names(object.list)[i+1],
                                        width = 8,
                                        height = 16)
draw(ht1 + ht2, ht_gap = unit(0.5, "cm"))

ht3 = netAnalysis_signalingRole_heatmap(object.list[[i]],
                                        pattern = "incoming",  # incoming
                                        signaling = pathway.union,
                                        title = names(object.list)[i],
                                        width = 8, height = 16,
                                        color.heatmap = "GnBu")
ht4 = netAnalysis_signalingRole_heatmap(object.list[[i+1]],
                                        pattern = "incoming",  # incoming
                                        signaling = pathway.union,
                                        title = names(object.list)[i+1],
                                        width = 8, height = 16,
                                        color.heatmap = "GnBu")
draw(ht3 + ht4, ht_gap = unit(0.5, "cm"))

ht5 = netAnalysis_signalingRole_heatmap(object.list[[i]],
                                        pattern = "all",  # overall
                                        signaling = pathway.union,
                                        title = names(object.list)[i],
                                        width = 8, height = 16,
                                        color.heatmap = "OrRd")
ht6 = netAnalysis_signalingRole_heatmap(object.list[[i+1]],
                                        pattern = "all",  # overall
                                        signaling = pathway.union,
                                        title = names(object.list)[i+1],
                                        width = 8, height = 16,
                                        color.heatmap = "OrRd")
draw(ht5 + ht6, ht_gap = unit(0.5, "cm"))

levels(cellchat@idents$joint)  # check cell subpopulations
netVisual_bubble(cellchat,
                 sources.use = 1,
                 targets.use = c(5:7),
                 comparison = c(2, 1),
                 angle.x = 45)

p7 <- netVisual_bubble(cellchat,
                       sources.use = 1,
                       targets.use = c(5:7),
                       comparison = c(2, 1),
                       max.dataset = 2,
                       title.name = "Increased signaling in rNPC",
                       angle.x = 45,
                       remove.isolate = T)  # "Increased" indicates ligand-receptor pairs with stronger communication probability in the comparison group
p8 <- netVisual_bubble(cellchat,
                       sources.use = 1,
                       targets.use = c(5:7),
                       comparison = c(2, 1),
                       max.dataset = 1,
                       title.name = "Decreased signaling in rNPC",
                       angle.x = 45,
                       remove.isolate = T)  # "Decreased" indicates ligand-receptor pairs with stronger communication probability in the control group
p7 + p8

# Using heatmaps:
pathways.show <- c("MHC-I")
par(mfrow = c(1, 2), xpd = TRUE)
ht <- list()
for (i in 1:length(object.list)) {
  ht[[i]] <- netVisual_heatmap(object.list[[i]],
                               signaling = pathways.show,
                               color.heatmap = "Reds",
                               sources.use = c(1, 2, 3, 4), targets.use = c(5, 6, 7),
                               title.name = paste(pathways.show, "signaling ", names(object.list)[i]))
}
ComplexHeatmap::draw(ht[[1]] + ht[[2]], ht_gap = unit(0.5, "cm"))

# Using network plots:
pathways.show <- c("MHC-I")  # select the target signaling pathway
weight.max <- getMaxWeight(object.list,
                           slot.name = c("netP"),
                           attribute = pathways.show)  # control edge weights across datasets

par(mfrow = c(1, 2), xpd = TRUE)
for (i in 1:length(object.list)) {
  netVisual_aggregate(object.list[[i]],
                      signaling = pathways.show,
                      layout = "circle",
                      sources.use = c(1, 2, 3, 4), targets.use = c(5, 6, 7),
                      edge.weight.max = weight.max[1],
                      edge.width.max = 10,
                      signaling.name = paste(pathways.show, names(object.list)[i]))
}

num.link <- sapply(object.list, function(x) {rowSums(x@net$count) + colSums(x@net$count) - diag(x@net$count)})

weight.MinMax <- c(min(num.link), max(num.link))
# Control bubble sizes across datasets
gg <- list()
for (i in 1:length(object.list)) {
  gg[[i]] <- netAnalysis_signalingRole_scatter(object.list[[i]],
                                               title = names(object.list)[i],
                                               weight.MinMax = weight.MinMax)
}
# Analyze the signaling roles in the aggregated cell-cell communication network across all signaling pathways
patchwork::wrap_plots(plots = gg)

pathways.show <- c("MHC-I")
gg <- list()
for (i in 1:length(object.list)) {
  gg[[i]] <- netAnalysis_signalingRole_scatter(object.list[[i]],
                                               signaling = pathways.show,
                                               title = paste(pathways.show, "signaling ", names(object.list)[i]))
}
patchwork::wrap_plots(plots = gg)