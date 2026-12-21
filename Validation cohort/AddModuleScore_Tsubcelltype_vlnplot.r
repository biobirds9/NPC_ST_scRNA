library(Seurat)
library(ggplot2)

Score_NPC <- readRDS("HRA010466_AddModuleScore_Tsubcelltype.rds")

###################pro_Tex_features
df <- Score_NPC@meta.data
df$group <- factor(df$group, levels = c("pNPC", "rNPC"))
pv <- wilcox.test(pro_Tex_features ~ group, data = df)$p.value
med <- tapply(df$pro_Tex_features, df$group, median, na.rm = TRUE)
mn  <- tapply(df$pro_Tex_features, df$group, mean, na.rm = TRUE)

med_diff <- med["pNPC"] - med["rNPC"]
mn_diff  <- mn["pNPC"]  - mn["rNPC"]

dir_txt <- ifelse(med_diff > 0, "pNPC > rNPC", "rNPC > pNPC")

ann_txt <- paste0(
  dir_txt,
  "\nmedian diff = ", signif(med_diff, 3),
  "\nmean diff = ",   signif(mn_diff, 3),
  "\np = ",           signif(pv, 3)
)

group_cols <- c("pNPC" = "#7fc97f", "rNPC" = "#beaed4")
col_dir <- ifelse(med_diff > 0, group_cols["pNPC"], group_cols["rNPC"])

rng <- range(df$pro_Tex_features, na.rm = TRUE)
y_ann <- mean(rng)

VlnPlot(Score_NPC, features = "pro_Tex_features",
        group.by = "group", pt.size = 0) +
  geom_boxplot(width = 0.12, outlier.shape = NA,
               alpha = 0.9, linewidth = 0.5, color = "black") +
  stat_summary(fun = median, geom = "crossbar",
               width = 0.12, linewidth = 0.3, color = "black", fill = NA) +
  scale_fill_manual(values = group_cols) +
  annotate("text", x = 1.5, y = y_ann, label = ann_txt,
           size = 3.5, hjust = 0.5, color = "black")


###################term_Tex_features
df <- Score_NPC@meta.data
df$group <- factor(df$group, levels = c("pNPC", "rNPC"))
pv <- wilcox.test(term_Tex_features ~ group, data = df)$p.value
med <- tapply(df$term_Tex_features, df$group, median, na.rm = TRUE)
mn  <- tapply(df$term_Tex_features, df$group, mean, na.rm = TRUE)

med_diff <- med["pNPC"] - med["rNPC"]
mn_diff  <- mn["pNPC"]  - mn["rNPC"]

dir_txt <- ifelse(med_diff > 0, "pNPC > rNPC", "rNPC > pNPC")

ann_txt <- paste0(
  dir_txt,
  "\nmedian diff = ", signif(med_diff, 3),
  "\nmean diff = ",   signif(mn_diff, 3),
  "\np = ",           signif(pv, 3)
)

group_cols <- c("pNPC" = "#7fc97f", "rNPC" = "#beaed4")
col_dir <- ifelse(med_diff > 0, group_cols["pNPC"], group_cols["rNPC"])

rng <- range(df$term_Tex_features, na.rm = TRUE)
y_ann <- mean(rng)

VlnPlot(Score_NPC, features = "term_Tex_features",
        group.by = "group", pt.size = 0) +
  geom_boxplot(width = 0.12, outlier.shape = NA,
               alpha = 0.9, linewidth = 0.5, color = "black") +
  stat_summary(fun = median, geom = "crossbar",
               width = 0.12, linewidth = 0.3, color = "black", fill = NA) +
  scale_fill_manual(values = group_cols) +
  annotate("text", x = 1.5, y = y_ann, label = ann_txt,
           size = 3.5, hjust = 0.5, color = "black")


###################Treg_features
df <- Score_NPC@meta.data
df$group <- factor(df$group, levels = c("pNPC", "rNPC"))
pv <- wilcox.test(Treg_features ~ group, data = df)$p.value
med <- tapply(df$Treg_features, df$group, median, na.rm = TRUE)
mn  <- tapply(df$Treg_features, df$group, mean, na.rm = TRUE)

med_diff <- med["pNPC"] - med["rNPC"]
mn_diff  <- mn["pNPC"]  - mn["rNPC"]

dir_txt <- ifelse(med_diff > 0, "pNPC > rNPC", "rNPC > pNPC")

ann_txt <- paste0(
  dir_txt,
  "\nmedian diff = ", signif(med_diff, 3),
  "\nmean diff = ",   signif(mn_diff, 3),
  "\np = ",           signif(pv, 3)
)

group_cols <- c("pNPC" = "#7fc97f", "rNPC" = "#beaed4")
col_dir <- ifelse(med_diff > 0, group_cols["pNPC"], group_cols["rNPC"])

rng <- range(df$Treg_features, na.rm = TRUE)
y_ann <- mean(rng)

VlnPlot(Score_NPC, features = "Treg_features",
        group.by = "group", pt.size = 0) +
  geom_boxplot(width = 0.12, outlier.shape = NA,
               alpha = 0.9, linewidth = 0.5, color = "black") +
  stat_summary(fun = median, geom = "crossbar",
               width = 0.12, linewidth = 0.3, color = "black", fill = NA) +
  scale_fill_manual(values = group_cols) +
  annotate("text", x = 1.5, y = y_ann, label = ann_txt,
           size = 3.5, hjust = 0.5, color = "black")
