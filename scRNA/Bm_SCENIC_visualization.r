library(stringr)
library(Seurat)
library(patchwork)
library(SummarizedExperiment)
library(SCopeLoomR)
library(AUCell)
library(SCENIC)
library(dplyr)
library(KernSmooth)
library(RColorBrewer)
library(plotly)
library(BiocParallel)
library(grid)
library(ComplexHeatmap)
library(data.table)
library(SCENIC)
library(qs)
library(BiocParallel)
setwd("Bcell_SCENIC_results")
################1. Load data################
register(MulticoreParam(workers = 6, progressbar = TRUE))
loom <- open_loom("Bm_SCENIC.loom")
sce <- readRDS("Bm.rds")
table(sce$subcelltype_second)
regulons_incidMat <- get_regulons(loom, column.attr.name="Regulons")
regulons_incidMat[1:4,1:4] 

# Convert regulons_incidMat into a list containing different regulons
regulons <- regulonsToGeneLists(regulons_incidMat) 
class(regulons)

# Extract information named RegulonsAUC from the loom file
regulonAUC <- get_regulons_AUC(loom,column.attr.name='RegulonsAUC')

# Extract regulon thresholds
regulonAucThresholds <- get_regulon_thresholds(loom)
tail(regulonAucThresholds[order(as.numeric(names(regulonAucThresholds)))])

# Extract embedding information from the loom file (no coordinate info from previous pySCENIC analysis)
embeddings <- get_embeddings(loom)
embeddings

# Take intersection
sub_regulonAUC <- regulonAUC[,match(colnames(sce),colnames(regulonAUC))]
dim(sub_regulonAUC)

sce 

# Check consistency
identical(colnames(sub_regulonAUC), colnames(sce))


# Build cell type annotation information
cellTypes <- data.frame(row.names = colnames(sce), 
                        subcelltype = sce$subcelltype_second)
head(cellTypes)
sub_regulonAUC[1:4,1:4] 
table(sce$subcelltype_second)
# Split according to the information needed
selectedResolution <- "subcelltype"
cellsPerGroup <- split(rownames(cellTypes),cellTypes[,selectedResolution]) 
# Keep unique/non-duplicated regulons
sub_regulonAUC <- sub_regulonAUC[onlyNonDuplicatedExtended(rownames(sub_regulonAUC)),] 
dim(sub_regulonAUC)


# Regulon Specificity Score (RSS)
selectedResolution <- "subcelltype"
rss <- calcRSS(AUC=getAUC(sub_regulonAUC), 
               cellAnnotation=cellTypes[colnames(sub_regulonAUC),selectedResolution]) 
rss=na.omit(rss)

################2. RSS_plot visualization################
dir.create('RSS_plot')
pdf('./RSS_plot/RSS_plot.pdf',width = 10, height = 20)
rssPlot <- plotRSS(rss,
                   labelsToDiscard = NULL, # specify row or column labels to discard in the heatmap
                   zThreshold = 0.3, # set the regulon threshold, default is 1
                   cluster_columns = FALSE, # whether to cluster columns
                   order_rows = T, # whether to order rows
                   thr = 0.01, # threshold parameter for filtering RSS values. Default is 0.01
                   varName = "cellType",
                   col.low = '#330066',  
                   col.mid = '#66CC66',  
                   col.high= '#FFCC33',
                   revCol = F,
                   verbose = TRUE)

rssPlot$plot
dev.off()

#########

for (i in unique(sce$subcelltype_second)) {
  pdf(paste0('./RSS_plot/RSS_plot_',i,'.pdf'),width = 8, height = 8)
  print(plotRSS_oneSet(rss, setName = i) )
  dev.off()
}

############Visualization for a specific celltype
B_rss <- as.data.frame(rss)#RSS-specific TF results
#Cell types to plot
table(sce$subcelltype_second)
celltype <- unique(sce$subcelltype_second)

for(i in 1:length(celltype)) {
  
  data_rank_plot <- cbind(as.data.frame(rownames(B_rss)),
                          as.data.frame(B_rss[,celltype[i]]))#extract data
  
  colnames(data_rank_plot) <- c("TF", "celltype")
  data_rank_plot=na.omit(data_rank_plot)#remove NA
  data_rank_plot <- data_rank_plot[order(data_rank_plot$celltype,decreasing=T),]#sort descending
  data_rank_plot$rank <- seq(1, nrow(data_rank_plot))#add rank
  
  p <- ggplot(data_rank_plot, aes(x=rank, y=celltype)) + 
    geom_point(size=3, shape=16, color="#1F77B4",alpha =0.4)+
    geom_point(data = data_rank_plot[1:6,],
               size=3, color='#DC050C')+ #select top 6 markers, adjust as needed
    theme_bw()+
    theme(axis.title = element_text(colour = 'black', size = 12),
          axis.text = element_text(colour = 'black', size = 10),
          axis.text.x = element_blank(),
          axis.ticks.x = element_blank())+
    labs(x='Regulons Rank', y='Specificity Score',title =celltype[i])+
    geom_text_repel(data= data_rank_plot[1:6,],
                    aes(label=TF), color="black", size=3, fontface="italic", 
                    arrow = arrow(ends="first", length = unit(0.01, "npc")), box.padding = 0.2,
                    point.padding = 0.3, segment.color = 'black', 
                    segment.size = 0.3, force = 1, max.iter = 3e3)
  ggsave(paste0('./RSS_plot/RSS_plot2_',celltype[i],'.pdf'),width = 8, height = 8)
}

################3. Heatmap visualization################
# Calculate the average activity of each regulon in each cell group, and store these average activity values in a matrix
# cellsPerGroup gives the sample list in different cell groups
# function(x)rowMeans(getAUC(sub_regulonAUC)[,x]) can calculate the average AUC value of regulons in each cell group
regulonActivity_byGroup <- sapply(cellsPerGroup,
                                  function(x) 
                                    rowMeans(getAUC(sub_regulonAUC)[,x]))
range(regulonActivity_byGroup)

# Filtering ¡ª but this method may not be appropriate
# regulonActivity_byGroup_filtered <- regulonActivity_byGroup[apply(regulonActivity_byGroup, 1, function(row) all(row >= 0.05)), ]
# regulonActivity_byGroup <- regulonActivity_byGroup_filtered

# Normalize the results
regulonActivity_byGroup_Scaled <- t(scale(t(regulonActivity_byGroup),
                                          center = T, scale=T)) 

# Scale processing of the same regulon across different clusters
dim(regulonActivity_byGroup_Scaled)
regulonActivity_byGroup_Scaled=regulonActivity_byGroup_Scaled[]
regulonActivity_byGroup_Scaled=na.omit(regulonActivity_byGroup_Scaled)


library(ComplexHeatmap)
library(circlize)
Heatmap(
  regulonActivity_byGroup_Scaled,
  name                         = "z-score",
  col                          = colorRamp2(seq(from=-2,to=2,length=11),
                                            rev(brewer.pal(11, "Spectral"))),
  show_row_names               = TRUE,
  show_column_names            = TRUE,
  row_names_gp                 = gpar(fontsize = 12),
  clustering_method_rows = "ward.D2",
  clustering_method_columns = "ward.D2",
  row_title_rot                = 0,
  cluster_rows                 = TRUE,
  cluster_row_slices           = FALSE,
  cluster_columns              = FALSE
)

head(regulonActivity_byGroup_Scaled)

p<- Heatmap(rss)
rss_df <- data.frame(p@matrix)
rss_df$diff <- rss_df[,1] - rss_df[,2]
head(rss_df)
top3_max <- rss_df %>% 
  top_n(3, diff) %>% 
  rownames()

top3_min <- rss_df %>% 
  top_n(-3, diff) %>% 
  rownames()

dir.create('Heatmap')
pdf('./Heatmap/all_heatmap.pdf',width = 6, height = 30)
pheatmap(rss)
dev.off()

pdf('./Heatmap/Top3_heatmap.pdf',width = 3.23, height = 4.28)
pheatmap(rss[c(top3_max,top3_min),])
dev.off()

################4. Dotplot visualization################
sce@meta.data<- cbind(sce@meta.data,t(sub_regulonAUC@assays@data@listData[["AUC"]]))

Idents(sce)<- sce$celltype
dir.create('Dotplot')
pdf('./Dotplot/Top3_regulon_dotplot.pdf',width = 8.8, height = 4)
DotPlot(sce,features = unique(c(top3_max,top3_min)),cols = 'RdBu')
dev.off()

### Dotplot_2 visualization
p <- DotPlot(sce,features = unique(c(top3_max,top3_min)))
exp <- p$data
library(forcats)
exp$features.plot <- as.factor(exp$features.plot)
exp$features.plot <- fct_inorder(exp$features.plot)
exp$id <- as.factor(exp$id)
exp$id <- fct_inorder(exp$id)
ggplot(exp,aes(x=id,y= features.plot))+
  geom_point(aes(size=`pct.exp`,
                 color=`avg.exp.scaled`))+
  geom_point(aes(size=`pct.exp`,color=`avg.exp.scaled`),
             shape=21,color="black",stroke=1)+
  theme(panel.background =element_blank(),
        axis.line=element_line(colour="black", size = 1),
        panel.grid = element_blank(),
        axis.text.x=element_text(size=11,color="black",angle=0), 
        axis.text.y=element_text(size=11,color="black"))+
  scale_color_gradientn(colors = colorRampPalette(c("white", "#00C1D4", "#FFED99","#FF7600"))(10))+
  labs(x=NULL,y=NULL)+coord_flip()
ggsave('./Dotplot/Top3_regulon_dotplot2.pdf',width = 8.8, height = 4)


library(Seurat)
library(tidyverse)
library(scCustomize)
library(viridis)
library(RColorBrewer)
library(gridExtra)
colnames(sce@meta.data)[1:25]
length(colnames(sce@meta.data))
pdf('./Dotplot/All_regulon_clustered_dotplot.pdf',height = 40, width = 12)
rownames(sub_regulonAUC)
Clustered_DotPlot(seurat_object = sce, 
                  colors_use_exp = c('gray','red'),
                  print_exp_quantiles = F,
                  features = rownames(sub_regulonAUC),
                  cluster_ident = F)
dev.off()

pdf('./Dotplot/Top3_regulon_clustered_dotplot.pdf',height = 8, width = 6)
Clustered_DotPlot(seurat_object = sce, 
                  colors_use_exp = c('gray','red'),
                  print_exp_quantiles = F,
                  features = unique(c(top3_max,top3_min)),
                  cluster_ident = T)
dev.off()

library(SCP)
pdf('./Dotplot/Top3_regulon_clustered_dotplot2.pdf',height = 8, width = 6)
GroupHeatmap(sce,
             features = c(top3_max,top3_min), group.by = "celltype",
             cluster_rows = TRUE, cluster_columns = TRUE, cluster_row_slices = TRUE, cluster_column_slices = TRUE,
             add_dot = TRUE, add_reticle = TRUE, heatmap_palette = "viridis",
             nlabel = 0, show_row_names = TRUE,
             ht_params = list(row_gap = unit(0, "mm"), row_names_gp = gpar(fontsize = 10)))
dev.off()

################5. Vlnplot violin plot visualization################
dir.create("Vlnplot")
my_comparisons <- list(c(as.character(unique(sce$celltype))))
for (i in c(top3_max,top3_min)) {
  VlnPlot(sce, features = i,add.noise = F)&
    theme_bw()&
    theme(axis.title.x = element_blank(), 
          axis.text.x = element_text(color = 'black',face = "bold", size = 12), 
          axis.text.y = element_text(color = 'black', face = "bold"),       
          axis.title.y = element_text(color = 'black', face = "bold", size = 15),     
          panel.grid.major = element_blank(),     
          panel.grid.minor = element_blank(),      
          panel.border = element_rect(color="black",size = 1.2, linetype="solid"),     
          panel.spacing = unit(0.12, "cm"),      
          plot.title = element_text(hjust = 0.5, face = "bold.italic"),    
          legend.position = 'none')&  
    stat_compare_means(method="t.test",hide.ns = F,   
                       comparisons = my_comparisons,                   
                       label="p.signif",                   
                       bracket.size=0.8,                  
                       tip.length=0, 
                       size=6)&  
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.1)))
  ggsave(paste0('./Vlnplot/',i,'_regulon_score_compared.pdf'),width = 9.7,height = 5.7)}

for (i in c(top3_max,top3_min)) {
  FeatureStatPlot(
    srt = sce, group.by = "celltype",
    stat.by = i, add_box = TRUE,
    comparisons = my_comparisons,
    bg.by = 'celltype')
  ggsave(paste0('./Vlnplot/',i,'_regulon_score_compared2.pdf'),width = 9.7,height = 5.7)
}

################6. Netplot visualization################
### netplot
# Read GRN data
dir.create('Netplot')
library(readr)
library(ggraph)
grn <- read_tsv("adj.counts.tsv")

# Select specific transcription factors to plot
selected_tf <- gsub("\\(\\+\\)", "", c(unique(top3_max,top3_min)))

# Select the top 10 most important target genes for each transcription factor
for (i in selected_tf) {
  
  sub_grn <- grn %>%
    filter(TF == i) %>%
    group_by(TF) %>%
    top_n(20, importance) %>%
    ungroup()
  
  # Create node data frame
  nodes <- data.frame(
    node = unique(c(sub_grn$TF, sub_grn$target))
  )
  
  # Assign size and color to each node
  nodes$node.size <- ifelse(nodes$node %in% selected_tf, 2, 1.5)
  nodes$node.colour <- ifelse(nodes$node %in% selected_tf, "yellow", "black")
  
  # Create edge data frame
  edges <- data.frame(
    from = sub_grn$TF,
    to = sub_grn$target,
    edge.width = sub_grn$importance,
    edge.colour = sub_grn$importance
  )
  
  # Convert to tidygraph object
  graph_data <- tidygraph::tbl_graph(nodes = nodes, edges = edges, directed = TRUE)
  
  # Plot network graph
  ggraph(graph_data, layout = "stress", circular = TRUE) +
    geom_edge_arc(aes(edge_colour = edge.colour, edge_width = edge.width)) +
    geom_node_point(aes(colour = node.colour, size = node.size)) +
    geom_node_label(aes(label = node), size = 3.5, repel = TRUE) +
    theme_void() +
    scale_color_manual(values = c("#FFDA00", "black")) +
    scale_edge_color_gradientn(colors = c("blue", "green", "yellow", "orange", "red")) +
    scale_edge_width_continuous(range = c(0.2, 1.5)) +
    scale_size_continuous(guide = "none") +  # remove the legend for node.size
    theme(
      legend.position = "right",
      legend.title = element_text(size = 10),
      legend.text = element_text(size = 8)
    ) +
    labs(edge_width = "Importance", edge_colour = "Importance")
  ggsave(paste0('./Netplot/',i,'_netplot.pdf'),width = 7, height = 5.8)
}