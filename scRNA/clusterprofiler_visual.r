setwd("DEG_clusterprofiler")
library(ggplot2)

# Read enrichment results (choose the dataset you need)
results = read.csv("./diff_state/enrichGO_all_results.csv")

ggplot(results, aes(x = reorder(Description, Count), Count, fill = group)) +
  geom_bar(stat = "identity", alpha = 0.7) +
  coord_flip() +
  theme_bw() +  # white background
  theme(panel.grid = element_blank()) +
  theme(panel.border = element_rect(color = "black", size = 0.6)) +
  labs(x = "", y = "Count") +
  scale_fill_manual(values = c("#7fc97f", "#beaed4"))  # colors for primary vs recurrent