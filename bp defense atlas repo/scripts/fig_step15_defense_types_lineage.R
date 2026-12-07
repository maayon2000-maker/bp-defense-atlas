# fig_step15_defense_types_lineage.R
# Which defense-system types make the South Asian genomes of one lineage carry fewer systems?
# Idea: take the lineage that holds most South Asian genomes (L3 in step 14) and compare,
#       type by type, three groups: India, Sri Lanka, and the other genomes of the lineage.
#       Two South Asian countries are shown apart so that one submitter batch cannot
#       pass as a regional pattern.
#   figure: for each defense-system type, % of genomes in the group carrying >= 1 system
# Input : bp_lineage_table.csv              (made by fig_step14_lineage_check.R)
#         bp_defense_genes_pangenome.tsv    (made by map_defense_to_pangenome.py)
# Output: Figures/fig_step15_defense_types_lineage.png
#         bp_defense_types_lineage.csv      (the table behind the figure)
# Note  : descriptive only. DefenseFinder predictions, 9 to 12 genomes per group, related
#         genomes inside a group: no p-values are given.

# 1. Packages
for (p in c("readr", "dplyr", "tidyr", "ggplot2")) {
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
}
library(readr); library(dplyr); library(tidyr); library(ggplot2)

data_dir <- "S:/Self Project/bp_defense_atlas"
fig_dir  <- file.path(data_dir, "Figures")
dir.create(fig_dir, showWarnings = FALSE)
top_n <- 20      # how many defense-system types to show (the most frequent ones)

# 2. Pick the lineage with most South Asian genomes and define the three groups
lin <- read_csv(file.path(data_dir, "bp_lineage_table.csv"), show_col_types = FALSE)
L <- names(which.max(table(lin$lineage[lin$region == "South Asia"])))
cat("Lineage used:", L, "\n")
lin <- lin %>% filter(lineage == L) %>%
  mutate(group = case_when(country == "India"     ~ "India",
                           country == "Sri Lanka" ~ "Sri Lanka",
                           region == "South Asia" ~ "Other South Asia",
                           TRUE                   ~ "Other genomes"))
grp_n <- lin %>% count(group)
cat("\nGenomes per group in", L, ":\n"); print(as.data.frame(grp_n))
cat("\nMedian defense systems per genome per group:\n")
print(as.data.frame(lin %>% group_by(group) %>%
        summarise(median = median(n_systems), min = min(n_systems), max = max(n_systems),
                  .groups = "drop")))

# 3. For each type: how many genomes of each group carry it (>= 1 system)
d <- read_tsv(file.path(data_dir, "bp_defense_genes_pangenome.tsv"),
              show_col_types = FALSE) %>% distinct(genome, sys_id, type) %>%
  inner_join(lin %>% select(genome, group), by = "genome")
carry <- d %>% distinct(genome, type, group) %>% count(type, group, name = "with_type")
tab <- expand_grid(type = unique(d$type), group = grp_n$group) %>%
  left_join(carry, by = c("type", "group")) %>%
  left_join(grp_n, by = "group") %>%
  mutate(with_type = coalesce(with_type, 0L), percent = 100 * with_type / n)
top_types <- tab %>% group_by(type) %>% summarise(tot = sum(with_type)) %>%
  arrange(desc(tot)) %>% slice_head(n = top_n) %>% pull(type)
tab <- tab %>% filter(type %in% top_types)
cat("\nGenomes carrying each type (count and %), top", top_n, "types:\n")
print(as.data.frame(tab %>% mutate(percent = round(percent)) %>%
        select(type, group, with_type, n, percent) %>% arrange(type, group)))
write.csv(tab, file.path(data_dir, "bp_defense_types_lineage.csv"), row.names = FALSE)

# 4. Figure: tiles coloured by %, numbers = genomes carrying the type
grp_levels <- c("India", "Sri Lanka", "Other South Asia", "Other genomes")
grp_levels <- grp_levels[grp_levels %in% grp_n$group]
tab$group <- factor(tab$group, levels = grp_levels)
tab$type  <- factor(tab$type, levels = rev(top_types))
x_lab <- setNames(paste0(grp_n$group, "\n(n=", grp_n$n, ")"), grp_n$group)
fig <- ggplot(tab, aes(group, type, fill = percent)) +
  geom_tile(colour = "white", linewidth = 0.4) +
  geom_text(aes(label = with_type), size = 2.2,
            colour = ifelse(tab$percent > 60, "white", "black")) +
  scale_fill_gradient(low = "grey95", high = "#0072B2", limits = c(0, 100),
                      name = "% of genomes") +
  scale_x_discrete(labels = x_lab[grp_levels]) +
  labs(x = NULL, y = NULL,
       caption = paste0("Lineage ", L, ". Numbers = genomes carrying >= 1 system of the type.")) +
  theme_minimal(base_size = 8) +
  theme(panel.grid = element_blank(), legend.key.size = unit(3, "mm"),
        plot.caption = element_text(size = 6, hjust = 0))
ggsave(file.path(fig_dir, "fig_step15_defense_types_lineage.png"), fig,
       width = 5, height = 5, dpi = 400)
cat("\nSaved figure to Figures.\n")
