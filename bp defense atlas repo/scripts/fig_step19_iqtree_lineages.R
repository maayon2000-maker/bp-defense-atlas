# fig_step19_iqtree_lineages.R
# Repeat steps 14 and 16 on the IQ-TREE (maximum-likelihood) tree instead of FastTree.
#   1. Cut the IQ-TREE tree into k lineages (same method as step 14) and compare them
#      with the step 14 lineages (FastTree)
#   2. Defense systems per genome inside each lineage, by region (step 14 tables + figure)
#   3. Inside the lineage with most South Asian genomes: tree distance and ANI for pairs
#      of genomes within India, within Sri Lanka, within the rest, and between them
#      (step 16 table + figure)
# Input : bp_metadata_clean.csv      (step 13)
#         bp_lineage_table.csv       (step 14, FastTree lineages; only read, not changed)
#         iqtree/bp_core.treefile    (step 17, the final file with support values)
#         skani_ani.txt              (step 4)
# Output: Figures/fig_step19_iqtree_lineages.png
#         Figures/fig_step19_srilanka_iqtree.png
#         bp_lineage_table_iqtree.csv, bp_srilanka_nearest_iqtree.csv
# Note  : descriptive only; no p-values (genomes in one lineage are not independent).
#         Lineages are a convenience cut (k chosen by us), not a taxonomy.

# 1. Packages
for (p in c("readr", "dplyr", "ggplot2", "patchwork", "ape", "phangorn")) {
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
}
library(readr); library(dplyr); library(ggplot2); library(patchwork)
library(ape); library(phangorn)

data_dir <- "S:/Self Project/bp_defense_atlas"
fig_dir  <- file.path(data_dir, "Figures")
dir.create(fig_dir, showWarnings = FALSE)
k <- 7          # number of lineages. k = 6 merges the two biggest lineages of the
                # FastTree cut into one group of 82 genomes; k = 7 separates them again.
                # Two lineages have only one genome each (outlier genomes).

# 2. Read metadata, the step 14 lineages (FastTree) and the IQ-TREE tree
meta <- read_csv(file.path(data_dir, "bp_metadata_clean.csv"), show_col_types = FALSE)
old  <- read_csv(file.path(data_dir, "bp_lineage_table.csv"), show_col_types = FALSE)
tree <- read.tree(file.path(data_dir, "iqtree", "bp_core.treefile"))
tree$node.label <- NULL                      # support values are not needed here
tree <- multi2di(tree); tree <- midpoint(tree)
stopifnot(setequal(tree$tip.label, meta$genome))

# 3. Cut the IQ-TREE tree into k lineages (average linkage on tree distances, as step 14)
TD <- cophenetic(tree)
cl <- cutree(hclust(as.dist(TD), method = "average"), k = k)
meta$cluster <- cl[meta$genome]
size_rank <- rank(-table(meta$cluster), ties.method = "first")   # L1 = biggest
meta$lineage <- factor(paste0("L", size_rank[as.character(meta$cluster)]),
                       levels = paste0("L", 1:k))
meta$old_lineage <- old$lineage[match(meta$genome, old$genome)]

cat("\nOld lineage (FastTree, rows) against new lineage (IQ-TREE, columns):\n")
print(table(old = meta$old_lineage, new = meta$lineage))

# 4. Step 14 tables on the new lineages
cat("\nGenomes per lineage and region:\n")
print(table(meta$lineage, meta$region))
by_lin <- meta %>% group_by(lineage) %>%
  summarise(genomes = n(), median = median(n_systems), min = min(n_systems),
            max = max(n_systems), .groups = "drop")
cat("\nDefense systems per genome, by lineage:\n"); print(as.data.frame(by_lin))
cat("\nSouth Asian genomes: lineage, country, submitter (counts):\n")
print(as.data.frame(meta %>% filter(region == "South Asia") %>%
        count(lineage, country, submitter)))
cat("\nInside each lineage with >= 3 South Asian AND >= 3 other genomes:\n")
inside <- meta %>% mutate(group = ifelse(region == "South Asia", "South Asia", "other")) %>%
  group_by(lineage, group) %>%
  summarise(genomes = n(), median = median(n_systems), min = min(n_systems),
            max = max(n_systems), .groups = "drop") %>%
  group_by(lineage) %>% filter(n() == 2, all(genomes >= 3))
if (nrow(inside) > 0) print(as.data.frame(inside)) else
  cat("none: no lineage has at least 3 genomes of both kinds\n")
write.csv(meta %>% select(genome, lineage, old_lineage, region, country, submitter, n_systems),
          file.path(data_dir, "bp_lineage_table_iqtree.csv"), row.names = FALSE)

# 5. Figure 1 (same layout as step 14)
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
  labs(x = NULL, y = "Genomes") +
  theme_classic(base_size = 8)
fig1 <- pa + pb + plot_layout(widths = c(1.4, 1)) + plot_annotation(tag_levels = "a")
ggsave(file.path(fig_dir, "fig_step19_iqtree_lineages.png"), fig1,
       width = 7.2, height = 3.6, dpi = 400)

# 6. Step 16 on the IQ-TREE tree: groups inside the lineage with most South Asian genomes
L <- names(which.max(table(meta$lineage[meta$region == "South Asia"])))
cat("\nLineage used for the relatedness comparison:", L, "\n")
lin <- meta %>% mutate(group = case_when(country == "India"     ~ "India",
                                         country == "Sri Lanka" ~ "Sri Lanka",
                                         TRUE                   ~ "Other"))
inL <- lin %>% filter(lineage == L)
cat("Genomes per group in", L, ":\n"); print(table(inL$group))

# ANI from skani's triangle file (same reading as step 4)
lines <- readLines(file.path(data_dir, "skani_ani.txt"))
n <- as.integer(lines[1])
rows <- strsplit(lines[2:(n + 1)], "\t")
acc <- sub(".*/(GC[AF]_[0-9]+\\.[0-9]+).*", "\\1", sapply(rows, `[`, 1))
M <- matrix(NA_real_, n, n, dimnames = list(acc, acc))
for (i in seq_len(n)) {
  v <- as.numeric(rows[[i]][-1])
  if (length(v) > 0) M[i, seq_along(v)] <- v
}
M[upper.tri(M)] <- t(M)[upper.tri(M)]
diag(M) <- 100

g <- inL$genome
pairs <- as.data.frame(t(combn(g, 2)), stringsAsFactors = FALSE)
names(pairs) <- c("a", "b")
grp <- setNames(inL$group, inL$genome)
pairs$pair_type <- mapply(function(x, y) paste(sort(c(grp[x], grp[y])), collapse = " - "),
                          pairs$a, pairs$b)
pairs$pair_type <- sub("^(.*) - \\1$", "within \\1", pairs$pair_type)
pairs$tree_dist <- mapply(function(x, y) TD[x, y], pairs$a, pairs$b)
pairs$ani       <- mapply(function(x, y) M[x, y],  pairs$a, pairs$b)
cat("\nPairs inside", L, "by type: IQ-TREE distance and ANI (median, min, max):\n")
print(as.data.frame(pairs %>% group_by(pair_type) %>%
  summarise(pairs = n(),
            tree_median = round(median(tree_dist), 4), tree_min = round(min(tree_dist), 4),
            tree_max = round(max(tree_dist), 4),
            ani_median = median(ani), ani_min = min(ani), ani_max = max(ani),
            .groups = "drop")))

# Closest relative of each Sri Lankan genome among all 153 (by ANI, then tree distance)
sl <- lin$genome[lin$group == "Sri Lanka"]
country <- setNames(lin$country, lin$genome)
nearest <- do.call(rbind, lapply(sl, function(x) {
  others <- setdiff(lin$genome, x)
  best <- others[order(-M[x, others], TD[x, others])][1]
  data.frame(genome = x, nearest = best, nearest_country = country[best],
             ani = M[x, best], tree_dist = round(TD[x, best], 4),
             n_systems = lin$n_systems[lin$genome == x])
}))
cat("\nClosest relative of each Sri Lankan genome (all 153 genomes searched):\n")
print(nearest, row.names = FALSE)
write.csv(nearest, file.path(data_dir, "bp_srilanka_nearest_iqtree.csv"), row.names = FALSE)

# 7. Figure 2 (same layout as step 16)
ord <- c("within India", "within Sri Lanka", "within Other",
         "India - Sri Lanka", "India - Other", "Other - Sri Lanka")
ord <- ord[ord %in% pairs$pair_type]
pairs$pair_type <- factor(pairs$pair_type, levels = ord)
mk <- function(yvar, ylab) {
  ggplot(pairs, aes(pair_type, .data[[yvar]])) +
    geom_jitter(width = 0.2, height = 0, size = 0.7, alpha = 0.5, colour = "#4C72B0") +
    stat_summary(fun = median, geom = "crossbar", width = 0.6, linewidth = 0.3,
                 colour = "black") +
    labs(x = NULL, y = ylab) +
    theme_classic(base_size = 8) +
    theme(axis.text.x = element_text(angle = 40, hjust = 1, size = 6))
}
fig2 <- mk("tree_dist", "Distance along the IQ-TREE tree") + mk("ani", "ANI (%)") +
  plot_annotation(tag_levels = "a",
    caption = paste0("Each dot = one pair of genomes in lineage ", L,
                     " (IQ-TREE cut). Black bar = median."))
ggsave(file.path(fig_dir, "fig_step19_srilanka_iqtree.png"), fig2,
       width = 6.5, height = 3.6, dpi = 400)
cat("\nSaved both figures to Figures.\n")
