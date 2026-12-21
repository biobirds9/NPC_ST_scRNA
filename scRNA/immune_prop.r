setwd("final_results")

metadata = read.csv("metadata_celltype_ident_delete_after.csv")
metadata = subset(metadata, celltype == "B cells" | celltype == "Mast cells" |
                    celltype == "Myeloid cells" | celltype == "Neutrophil" |
                    celltype == "NK cells" | celltype == "Plasma cells" |
                    celltype == "T cells")

metadata$celltype = factor(metadata$celltype,
                           levels = c("B cells", "Plasma cells", "Mast cells",
                                      "Myeloid cells", "Neutrophil", "NK cells", "T cells"))

prop_pie <- function(object, seurat_by = "celltype", pheno_by, palette = "npg", labels = FALSE) {

  # 0. Packages
  if (!require(ggrepel)) {
    install.packages("ggrepel")
    library(ggrepel)
  }

  if (!require(ggsci)) {
    install.packages("ggsci")
    library(ggsci)
  }

  if (!require(tidyverse)) {
    install.packages("tidyverse")
    library(tidyverse)
  }

  if (!require(ggplot2)) {
    install.packages("ggplot2")
    library(ggplot2)
  }

  # 1. Get plot data
  plot_data <- object %>%
    dplyr::select({{pheno_by}}, {{seurat_by}})

  plot_data <- table(plot_data[[seurat_by]], plot_data[[pheno_by]]) %>%
    as.data.frame() %>%
    group_by(Var2) %>%
    mutate(Total = sum(Freq),
           Proportion = round((Freq / Total) * 100, 2),
           labels = scales::percent(Freq / Total)) %>%
    mutate(text_y = Total - (Freq / 2)) %>%
    dplyr::rename(pheno_by = "Var2") %>%
    dplyr::rename(seurat_by = "Var1")

  # 2. Set palette
  if (palette == "npg") {
    colors <- colorRampPalette((pal_npg("nrc")(9)))(length(unique(plot_data$seurat_by)))  # npg
  } else if (palette == "jama") {
    colors <- colorRampPalette((pal_jama("default")(7)))(length(unique(plot_data$seurat_by)))  # jama
  } else if (palette == "jco") {
    colors <- colorRampPalette((pal_jco("default")(10)))(length(unique(plot_data$seurat_by)))  # jco
  } else if (palette == "lancet") {
    colors <- colorRampPalette((pal_lancet("default")(8)))(length(unique(plot_data$seurat_by)))  # lancet
  } else if (palette == "nejm") {
    colors <- colorRampPalette((pal_nejm("default")(8)))(length(unique(plot_data$seurat_by)))  # nejm
  }

  # 3. Plot
  p <- ggplot(plot_data, aes(x = "", y = Proportion, fill = seurat_by)) +
    geom_bar(width = 1, stat = "identity", color = "white") +
    coord_polar(theta = "y", start = 0) +  # theta = "y" maps y values to polar angle
    theme_void() +
    facet_wrap(~ pheno_by) +
    labs(fill = seurat_by) +
    xlab("") +
    scale_color_manual(values = colors) +
    scale_fill_manual(values = colors)

  if (labels) {
    p <- p + geom_label_repel(aes(label = labels, y = Proportion / 2),
                              size = 2,
                              nudge_x = 0.6,
                              nudge_y = 0.6,
                              show.legend = FALSE,
                              segment.color = "grey50",
                              max.overlaps = 50)
  }

  return(p)
}

colors <- c("#EC7395", "#E48A8B", "#242221", "#CDB13D", "#815E22", "#4065E3", "#4CA6DA")
prop_pie(object = metadata, seurat_by = "celltype", pheno_by = "group") +
  scale_color_manual(values = colors) +
  scale_fill_manual(values = colors)