# fig_step8_core_tree.R
# Does defense content follow relatedness in B. pseudomallei (153 genomes)?
#   1. Mantel test: distance on the core-genome tree vs difference in defense content
#   2. Figure: tree + present/absent grid for the 12 most common defense system types
# Input : bp_core_tree.nwk                    (FastTree tree, made in Ubuntu)
#         bp_defense_genes_pangenome.tsv      (made by map_defense_to_pangenome.py)
# Output: Figures/fig_step8_core_tree_defense.png
# Note  : the tree is exploratory (FastTree on variable sites only), so its branch
#         lengths are inflated; the Mantel test uses ranks, so it is not affected much.

# 1. Install any missing packages (only the first time)
for (p in c("ape", "phangorn", "vegan", "dplyr", "tidyr", "ggplot2")) {
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
}
if (!requireNamespace("ggtree", quietly = TRUE)) {
  if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
  BiocManager::install("ggtree")
}
library(ape); library(phangorn); library(vegan)
library(dplyr); library(tidyr); library(ggplot2); library(ggtree)

data_dir <- "S:/Self Project/bp_defense_atlas"
fig_dir  <- file.path(data_dir, "Figures")
dir.create(fig_dir, showWarnings = FALSE)

# 2. Read the tree; make it binary; put the root at the midpoint (display only)
tree <- read.tree(file.path(data_dir, "bp_core_tree.nwk"))
tree$node.label <- NULL            # drop FastTree support values (not plotted)
tree <- multi2di(tree)
tree <- midpoint(tree)
cat("Genomes in tree:", Ntip(tree), "\n")

# 3. Read defense systems: one row per system per genome
d <- read.delim(file.path(data_dir, "bp_defense_genes_pangenome.tsv"),
                stringsAsFactors = FALSE) %>%
  distinct(genome, sys_id, type)
cat("Tree genomes found in defense table:", sum(tree$tip.label %in% d$genome),
    "of", Ntip(tree), "\n")

# 4. Presence/absence of each system type per genome
pa <- d %>% distinct(genome, type) %>% mutate(v = 1L) %>%
  pivot_wider(names_from = type, values_from = v, values_fill = 0L) %>%
  as.data.frame()
rownames(pa) <- pa$genome; pa$genome <- NULL
pa <- pa[tree$tip.label, , drop = FALSE]      # same order as the tree tips
pa[is.na(pa)] <- 0L                           # tips with no system at all
rownames(pa) <- tree$tip.label

# 5. Mantel test: tree distance vs difference in defense content
keep <- rowSums(pa) > 0
cat("Genomes with at least 1 defense system:", sum(keep), "\n")
pat <- cophenetic.phylo(tree)[rownames(pa)[keep], rownames(pa)[keep]]
dis <- vegdist(pa[keep, ], method = "jaccard", binary = TRUE)
set.seed(1)
m <- mantel(as.dist(pat), dis, method = "spearman", permutations = 9999)
print(m)

# 6. Figure: tree + present/absent grid for the 12 most common types
top <- names(sort(colSums(pa), decreasing = TRUE))[1:12]
hm  <- pa[, top, drop = FALSE]
hm[] <- lapply(hm, function(x) factor(ifelse(x == 1, "present", "absent"),
                                      levels = c("absent", "present")))
rownames(hm) <- tree$tip.label

show_names <- TRUE    # TRUE = write the genome accession at every tip (tall figure)
                      # FALSE = short figure without names

p <- ggtree(tree, linewidth = 0.3)
tree_h <- max(node.depth.edgelength(tree))        # length of the longest root-to-tip path
if (show_names) {
  p <- p + geom_tiplab(size = 2, align = TRUE, linesize = 0.1, offset = 0.01 * tree_h)
}
p2 <- gheatmap(p, hm, offset = if (show_names) 0.40 * tree_h else 0,
               width = 0.6, color = NA, font.size = 2.5,
               colnames_position = "top", colnames_angle = 90, hjust = 0) +
  scale_fill_manual(values = c(absent = "grey92", present = "#10345E"), name = NULL) +
  coord_cartesian(clip = "off") +
  theme(plot.margin = margin(100, 5, 5, 5), legend.position = "bottom")

out_name <- if (show_names) "fig_step8_core_tree_defense_names.png" else "fig_step8_core_tree_defense.png"
ggsave(file.path(fig_dir, out_name),
       p2, width = 7.2, height = if (show_names) 22 else 8.5, dpi = 400)
cat("Saved figure to Figures.\n")
