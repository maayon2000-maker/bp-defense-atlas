# fig_step14_lineage_check.R
# Is the lower defense-system count of South Asian genomes just a lineage effect?
# Idea: cut the core-genome tree into a few big lineages, then look at defense systems
#       per genome INSIDE each lineage, coloured by region.
#   a: defense systems per genome, one column per lineage, dots coloured by region
#   b: number of genomes per lineage and region (stacked bars)
# Input : bp_metadata_clean.csv   (made by fig_step13_metadata.R)
#         bp_core_tree.nwk        (FastTree tree, made in Ubuntu)
# Output: Figures/fig_step14_lineage_check.png
#         bp_lineage_table.csv    (genome, lineage, region, defense systems)
# Note  : descriptive only. The lineages are cut from an exploratory FastTree tree with a
#         number of lineages (k) that we choose, so they are a convenience, not a
#         taxonomy. No p-values are given: genomes in one lineage are not independent.

# 1. Packages (the same ones as step 13)
for (p in c("readr", "dplyr", "ggplot2", "patchwork", "ape", "phangorn")) {
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
}
library(readr); library(dplyr); library(ggplot2); library(patchwork)
library(ape); library(phangorn)

data_dir <- "S:/Self Project/bp_defense_atlas"
fig_dir  <- file.path(data_dir, "Figures")
dir.create(fig_dir, showWarnings = FALSE)
k <- 6          # number of lineages to cut the tree into (change this to test 4, 8, ...)

# 2. Read the cleaned metadata and the tree
meta <- read_csv(file.path(data_dir, "bp_metadata_clean.csv"), show_col_types = FALSE)
tree <- read.tree(file.path(data_dir, "bp_core_tree.nwk"))
tree$node.label <- NULL
tree <- multi2di(tree); tree <- midpoint(tree)

# 3. Cut the tree into k lineages (average-linkage clustering of the tree distances)
tree_dist <- cophenetic(tree)
cl <- cutree(hclust(as.dist(tree_dist), method = "average"), k = k)
meta$cluster <- cl[meta$genome]
size_rank <- rank(-table(meta$cluster), ties.method = "first")      # L1 = biggest lineage
meta$lineage <- paste0("L", size_rank[as.character(meta$cluster)])
meta$lineage <- factor(meta$lineage, levels = paste0("L", 1:k))

# 4. Print the tables
cat("\nGenomes per lineage and region:\n")
print(table(meta$lineage, meta$region))
cat("\nDefense systems per genome, by lineage:\n")
by_lin <- meta %>% group_by(lineage) %>%
  summarise(genomes = n(), median = median(n_systems), min = min(n_systems),
            max = max(n_systems), .groups = "drop")
print(as.data.frame(by_lin))
cat("\nSouth Asian genomes: lineage, country, submitter (counts):\n")
print(as.data.frame(meta %>% filter(region == "South Asia") %>%
        count(lineage, country, submitter)))
cat("\nInside each lineage that has >= 3 South Asian AND >= 3 other genomes:\n")
inside <- meta %>% mutate(group = ifelse(region == "South Asia", "South Asia", "other")) %>%
  group_by(lineage, group) %>%
  summarise(genomes = n(), median = median(n_systems), min = min(n_systems),
            max = max(n_systems), .groups = "drop") %>%
  group_by(lineage) %>% filter(n() == 2, all(genomes >= 3))
if (nrow(inside) > 0) print(as.data.frame(inside)) else
  cat("none: no lineage has at least 3 genomes of both kinds\n")
write.csv(meta %>% select(genome, lineage, region, country, submitter, n_systems),
          file.path(data_dir, "bp_lineage_table.csv"), row.names = FALSE)

# 5. Figure
pal <- c("Southeast Asia" = "#E69F00", "South Asia" = "#56B4E9", "Oceania" = "#009E73",
         "Africa" = "#F0E442", "Americas" = "#0072B2", "East Asia" = "#CC79A7",
         "Other" = "#D55E00", "Unknown" = "grey60")
lab <- setNames(paste0(by_lin$lineage, "\n(n=", by_lin$genomes, ")"), by_lin$lineage)
meta$region <- factor(meta$region, levels = names(pal))
pa <- ggplot(meta, aes(lineage, n_systems, colour = region)) +
  geom_jitter(width = 0.2, height = 0, size = 1.2, alpha = 0.8) +
  stat_summary(fun = median, geom = "crossbar", width = 0.6, linewidth = 0.3,
               colour = "black") +
  scale_colour_manual(values = pal, name = NULL, drop = FALSE) +
  scale_x_discrete(labels = lab) +
  labs(x = NULL, y = "Defense systems per genome") +
  theme_classic(base_size = 8) +
  theme(legend.key.size = unit(3, "mm"), legend.text = element_text(size = 6))
pb <- ggplot(meta, aes(lineage, fill = region)) +
  geom_bar() +
  scale_fill_manual(values = pal, guide = "none", drop = FALSE) +
  scale_x_discrete(labels = lab) +
  labs(x = NULL, y = "Genomes") +
  theme_classic(base_size = 8)
fig <- pa + pb + plot_layout(widths = c(1.4, 1)) + plot_annotation(tag_levels = "a")
ggsave(file.path(fig_dir, "fig_step14_lineage_check.png"), fig,
       width = 7.2, height = 3.6, dpi = 400)
cat("\nSaved figure to Figures.\n")
