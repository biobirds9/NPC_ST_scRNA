library(dplyr)
library(tidyr)
library(ggplot2)
library(ggpubr)

# df must contain: patient, group, celltype, subcelltype
df <- read.csv("final_metadata_celltype_subcelltype.csv")

df$group <- factor(df$group, levels = c("iNPC", "rNPC"))

# ======== 1. Myeloid cells only ========
df_mye <- df %>% filter(celltype == "Myeloid cells")

# absolute counts per patient x subcelltype
sub_by_patient <- df_mye %>%
  count(group, patient, subcelltype, name = "n_cells")

# ======== 2. Proportion per patient ========
# total myeloid cells per patient
patient_total <- sub_by_patient %>%
  group_by(group, patient) %>%
  summarise(total_mye = sum(n_cells), .groups = "drop")

sub_prop <- sub_by_patient %>%
  left_join(patient_total, by = c("group", "patient")) %>%
  mutate(prop = n_cells / total_mye)

# ======== 3. Statistics function ========
stat_by_group <- function(data, value_col) {
  data %>%
    group_by(subcelltype) %>%
    summarise(
      n_iNPC = sum(group == "iNPC"),
      n_rNPC = sum(group == "rNPC"),
      mean_iNPC = mean(.data[[value_col]][group == "iNPC"], na.rm = TRUE),
      mean_rNPC = mean(.data[[value_col]][group == "rNPC"], na.rm = TRUE),
      median_iNPC = median(.data[[value_col]][group == "iNPC"], na.rm = TRUE),
      median_rNPC = median(.data[[value_col]][group == "rNPC"], na.rm = TRUE),
      p_welch = tryCatch(
        t.test(.data[[value_col]] ~ group)$p.value,
        error = function(e) NA_real_
      ),
      p_wilcox = tryCatch(
        wilcox.test(.data[[value_col]] ~ group, exact = FALSE)$p.value,
        error = function(e) NA_real_
      ),
      .groups = "drop"
    ) %>%
    mutate(
      p_welch_adj  = p.adjust(p_welch,  method = "BH"),
      p_wilcox_adj = p.adjust(p_wilcox, method = "BH")
    ) %>%
    arrange(p_welch_adj)
}

# absolute counts
sub_stats_count <- stat_by_group(sub_by_patient, "n_cells")

# proportions
sub_stats_prop <- stat_by_group(sub_prop, "prop")

print(sub_stats_count)
print(sub_stats_prop)

# ======== 4. Plots ========
group_cols <- c("iNPC" = "#7fc97f", "rNPC" = "#beaed4")

# 4a. absolute counts: facet by subcelltype
p_count_facet <- ggplot(sub_by_patient, aes(x = group, y = n_cells, fill = group)) +
  geom_boxplot(width = 0.5, outlier.shape = NA, alpha = 0.6) +
  geom_jitter(width = 0.12, size = 2, shape = 21, fill = "white") +
  facet_wrap(~ subcelltype, scales = "free_y", ncol = 4) +
  scale_fill_manual(values = group_cols) +
  stat_compare_means(method = "t.test", label = "p.format", na.rm = TRUE) +
  labs(x = NULL, y = "Cell count per patient") +
  theme_bw() +
  theme(panel.grid = element_blank(), legend.position = "none")

# 4b. absolute counts: x-axis = subcelltype
p_count_x <- ggplot(sub_by_patient, aes(x = subcelltype, y = n_cells, fill = group)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.6,
               position = position_dodge(0.8)) +
  geom_point(position = position_jitterdodge(jitter.width = 0.1,
                                             dodge.width = 0.8),
             size = 1.8, shape = 21, fill = "white") +
  scale_fill_manual(values = group_cols) +
  labs(x = NULL, y = "Cell count per patient") +
  theme_bw() +
  theme(panel.grid = element_blank(),
        axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "top")

# 4c. proportions: facet by subcelltype
p_prop_facet <- ggplot(sub_prop, aes(x = group, y = prop, fill = group)) +
  geom_boxplot(width = 0.5, outlier.shape = NA, alpha = 0.6) +
  geom_jitter(width = 0.12, size = 2, shape = 21, fill = "white") +
  facet_wrap(~ subcelltype, scales = "free_y", ncol = 4) +
  scale_fill_manual(values = group_cols) +
  stat_compare_means(method = "t.test", label = "p.format", na.rm = TRUE) +
  labs(x = NULL, y = "Proportion of myeloid cells per patient") +
  theme_bw() +
  theme(panel.grid = element_blank(), legend.position = "none")

# 4d. proportions: x-axis = subcelltype
p_prop_x <- ggplot(sub_prop, aes(x = subcelltype, y = prop, fill = group)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.6,
               position = position_dodge(0.8)) +
  geom_point(position = position_jitterdodge(jitter.width = 0.1,
                                             dodge.width = 0.8),
             size = 1.8, shape = 21, fill = "white") +
  scale_fill_manual(values = group_cols) +
  labs(x = NULL, y = "Proportion of myeloid cells per patient") +
  theme_bw() +
  theme(panel.grid = element_blank(),
        axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "top")

print(p_count_facet)
print(p_count_x)
print(p_prop_facet)
print(p_prop_x)

# ======== 5. Save ========
# write.csv(sub_stats_count, "Myeloid_subcelltype_count_stats.csv", row.names = FALSE)
# write.csv(sub_stats_prop,  "Myeloid_subcelltype_prop_stats.csv",  row.names = FALSE)

# ggsave("Myeloid_count_facet.pdf", p_count_facet, width = 12, height = 8)
# ggsave("Myeloid_count_xaxis.pdf", p_count_x,     width = 10, height = 6)
# ggsave("Myeloid_prop_facet.pdf",  p_prop_facet,  width = 12, height = 8)
# ggsave("Myeloid_prop_xaxis.pdf",  p_prop_x,      width = 10, height = 6)