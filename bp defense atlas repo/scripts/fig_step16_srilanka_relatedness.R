# fig_step16_srilanka_relatedness.R
# Are the 9 Sri Lankan genomes (and the 9 Indian ones) close relatives of each other?
# Idea: inside the lineage that holds most South Asian genomes (L3 in step 14), compare
#       how far apart genomes are, for pairs taken within India, within Sri Lanka, within
#       the other genomes of the lineage, and between these groups.
#   a: distance along the core tree (patristic distance) for each type of pair
#   b: ANI (average nucleotide identity, skani) for each type of pair
# Input : bp_lineage_table.csv   (made by fig_step14_lineage_check.R)
#         bp_core_tree.nwk       (FastTree tree, made in Ubuntu)
#         skani_ani.txt          (made by skani triangle, step 4)
# Output: Figures/fig_step16_srilanka_relatedness.png
#         bp_srilanka_nearest.csv (closest relative of each Sri Lankan genome)
# Note  : descriptive only. Tree distances come from the exploratory FastTree tree.
#         skani prints ANI with two decimals, so differences below 0.01% are not seen.
#         The 153 genomes were already reduced at 99.99% ANI, so no pair is above 99.99%.

# 1. Packages
for (p in c("readr", "dplyr", "ggplot2", "patchwork", "ape", "phangorn")) {
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
}
library(readr); library(dplyr); library(ggplot2); library(patchwork)
library(ape); library(phangorn)

data_dir <- "S:/Self Project/bp_defense_atlas"
fig_dir  <- file.path(data_dir, "Figures")
dir.create(fig_dir, showWarnings = FALSE)

# 2. Groups inside the lineage with most South Asian genomes
lin <- read_csv(file.path(data_dir, "bp_lineage_table.csv"), show_col_types = FALSE)
L <- names(which.max(table(lin$lineage[lin$region == "South Asia"])))
cat("Lineage used:", L, "\n")
lin <- lin %>% mutate(group = case_when(country == "India"     ~ "India",
                                        country == "Sri Lanka" ~ "Sri Lanka",
                                        TRUE                   ~ "Other"))
inL <- lin %>% filter(lineage == L)
cat("Genomes per group in", L, ":\n"); print(table(inL$group))

# 3. Tree distances (patristic distance = sum of branch lengths between two genomes)
tree <- read.tree(file.path(data_dir, "bp_core_tree.nwk"))
tree$node.label <- NULL
tree <- multi2di(tree); tree <- midpoint(tree)
TD <- cophenetic(tree)

# 4. ANI from skani's triangle file (same reading as step 4)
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

# 5. All pairs of genomes inside the lineage, labelled by the type of pair
g <- inL$genome
pairs <- as.data.frame(t(combn(g, 2)), stringsAsFactors = FALSE)
names(pairs) <- c("a", "b")
grp <- setNames(inL$group, inL$genome)
pairs$pair_type <- mapply(function(x, y) paste(sort(c(grp[x], grp[y])), collapse = " - "),
                          pairs$a, pairs$b)
pairs$pair_type <- sub("^(.*) - \\1$", "within \\1", pairs$pair_type)
pairs$tree_dist <- mapply(function(x, y) TD[x, y], pairs$a, pairs$b)
pairs$ani       <- mapply(function(x, y) M[x, y],  pairs$a, pairs$b)
cat("\nPairs inside", L, "by type: tree distance and ANI (median, min, max):\n")
print(as.data.frame(pairs %>% group_by(pair_type) %>%
  summarise(pairs = n(),
            tree_median = round(median(tree_dist), 4), tree_min = round(min(tree_dist), 4),
            tree_max = round(max(tree_dist), 4),
            ani_median = median(ani), ani_min = min(ani), ani_max = max(ani),
            .groups = "drop")))

# 6. Closest relative of each Sri Lankan genome among all 153 (by ANI, then tree distance)
sl <- inL$genome[inL$group == "Sri Lanka"]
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
write.csv(nearest, file.path(data_dir, "bp_srilanka_nearest.csv"), row.names = FALSE)

# 7. Figure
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
pa <- mk("tree_dist", "Distance along the core tree")
pb <- mk("ani", "ANI (%)")
fig <- pa + pb + plot_annotation(tag_levels = "a",
  caption = paste0("Each dot = one pair of genomes in lineage ", L,
                   ". Black bar = median."))
ggsave(file.path(fig_dir, "fig_step16_srilanka_relatedness.png"), fig,
       width = 6.5, height = 3.6, dpi = 400)
cat("\nSaved figure to Figures.\n")
