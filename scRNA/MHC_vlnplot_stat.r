library(ggplot2)
library(Seurat)
library(ggpubr)
Epithelial <- readRDS("malignant.rds")


gene <- "HLA-A"
expr <- FetchData(Epithelial, vars = gene, layer = "data")[[gene]]
grp  <- Epithelial$group

med <- tapply(expr, grp, median, na.rm = TRUE)
mn  <- tapply(expr, grp, mean,   na.rm = TRUE)
pv  <- wilcox.test(expr ~ grp)$p.value

ann_txt <- paste0("median diff = ", round(med["iNPC"] - med["rNPC"], 3),
                  "\nmean diff = ", round(mn["iNPC"] - mn["rNPC"], 3),
                  "\np = ", signif(pv, 3))

VlnPlot(Epithelial, features = gene, group.by = "group", pt.size = 0) +
  geom_boxplot(width = 0.12, outlier.shape = NA,
               alpha = 0.9, linewidth = 0.5, color = "black") +
  stat_summary(fun = median, geom = "crossbar",
               width = 0.12, linewidth = 0.3, color = "black", fill = NA) +
  scale_fill_manual(values = c("iNPC" = "#7fc97f", "rNPC" = "#beaed4")) +
  annotate("text", x = 1.5, y = mean(range(expr, na.rm = TRUE)),
           label = ann_txt, size = 3.5, color = "black")
