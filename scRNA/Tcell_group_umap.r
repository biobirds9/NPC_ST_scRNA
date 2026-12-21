library(Seurat)
library(ggplot2)

Tcell = readRDS("T_cell_seurat_reduction_reduction1.2.rds")
iNPC = subset(Tcell,group == "iNPC")
iNPC_umap_plot = DimPlot(iNPC, reduction = "umap", cols = my_palette)
ggsave("T_results_resolution1.2/iNPC_UMAP_plot.pdf", plot = iNPC_umap_plot)

rNPC = subset(Tcell,group == "rNPC")
rNPC_umap_plot = DimPlot(rNPC, reduction = "umap", cols = my_palette)
ggsave("T_results_resolution1.2/rNPC_UMAP_plot.pdf", plot = rNPC_umap_plot)

cell.prop<-as.data.frame(prop.table(table(Idents(Tcell), Tcell$group)))
colnames(cell.prop)<-c("seurat_clusters","group","proportion")
ggplot(cell.prop,aes(group,proportion,fill=seurat_clusters))+
  geom_bar(stat="identity",position="fill")+
  ggtitle("")+
  theme_bw()+
  theme(axis.ticks.length=unit(0.5,'cm'))+
  guides(fill=guide_legend(title=NULL))+
  scale_fill_manual(values = my_palette)
ggsave("T_results_resolution1.2/Tcell_clusters_propotion.pdf",path = "./", width = 30, height = 30, units = "cm")