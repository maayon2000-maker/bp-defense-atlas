# fig_step18_compare_trees.R
# Do the results of steps 8, 14 and 15 hold on the IQ-TREE tree (maximum likelihood)
# instead of the FastTree tree?
#   1. Robinson-Foulds distance between the two trees (how many branch splits differ)
#   2. IQ-TREE ultrafast bootstrap support summary (if the tree file has support values)
#   3. Mantel test (tree distance vs defense content) on each tree
#   4. Do the step 14 lineages (and the India and Sri Lanka groups of L3) still form
#      single branches of the tree?
#   figure: distance between every pair of genomes, FastTree vs IQ-TREE
# Input : bp_core_tree.nwk          (FastTree tree, step 8)
#         iqtree/bp_core.treefile   (IQ-TREE tree, step 17)
#         bp_lineage_table.csv      (made by fig_step14_lineage_check.R)
#         bp_defense_genes_pangenome.tsv
# Output: Figures/fig_step18_tree_comparison.png
# Note  : descriptive only. UFBoot values of 95 or more are the usual cut-off for a
#         well-supported branch (Hoang et al. 2018, Mol Biol Evol 35:518-522).

# 1. Packages
for (p in c("ape", "phangorn", "vegan", "dplyr", "tidyr", "readr", "ggplot2")) {
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
}
library(ape); library(phangorn); library(vegan)
library(dplyr); library(tidyr); library(readr); library(ggplot2)

data_dir <- "S:/Self Project/bp_defense_atlas"
fig_dir  <- file.path(data_dir, "Figures")
dir.create(fig_dir, showWarnings = FALSE)

# 2. Read the trees (tree_iq keeps its support values for now)
tree_ft <- read.tree(file.path(data_dir, "bp_core_tree.nwk"))
tree_ft$node.label <- NULL
tree_iq <- read.tree(file.path(data_dir, "iqtree", "bp_core.treefile"))
cat("Tips: FastTree", Ntip(tree_ft), "| IQ-TREE", Ntip(tree_iq), "\n")
stopifnot(setequal(tree_ft$tip.label, tree_iq$tip.label))

# 3. Bootstrap support in the IQ-TREE file (UFBoot values, 0-100)
sup <- suppressWarnings(as.numeric(tree_iq$node.label))
if (length(sup) > 0 && sum(!is.na(sup)) > 0) {
  sup <- sup[!is.na(sup)]
  cat("\nIQ-TREE support values (internal branches):", length(sup), "\n")
  cat("  >= 95:", sum(sup >= 95), "(", round(100 * mean(sup >= 95)), "% )\n")
  cat("  70-94:", sum(sup >= 70 & sup < 95), "\n")
  cat("  < 70 :", sum(sup < 70), "\n")
} else {
  cat("\nThe IQ-TREE file has no support values yet (the bootstrap was probably still\n",
      "running when the file was written; use the file again when the run has ended).\n")
}
tree_iq$node.label <- NULL
tree_ft <- multi2di(tree_ft); tree_iq <- multi2di(tree_iq)
tree_ft <- midpoint(tree_ft); tree_iq <- midpoint(tree_iq)

# 4. Robinson-Foulds distance (0 = same branching pattern, 1 = nothing in common)
rf  <- RF.dist(tree_ft, tree_iq, normalize = FALSE, check.labels = TRUE, rooted = FALSE)
rfn <- RF.dist(tree_ft, tree_iq, normalize = TRUE,  check.labels = TRUE, rooted = FALSE)
cat("\nRobinson-Foulds distance:", rf, "(normalised:", round(rfn, 3), ")\n")

# 5. Distances between all pairs of genomes on both trees
g <- sort(tree_ft$tip.label)
D_ft <- cophenetic.phylo(tree_ft)[g, g]
D_iq <- cophenetic.phylo(tree_iq)[g, g]
pairs <- data.frame(fasttree = D_ft[lower.tri(D_ft)], iqtree = D_iq[lower.tri(D_iq)])
rho <- cor(pairs$fasttree, pairs$iqtree, method = "spearman")
cat("Spearman correlation of pairwise tree distances:", round(rho, 3), "\n")

# 6. Mantel test on each tree (same as step 8: Spearman, Jaccard, 9999 permutations)
d_all <- read_tsv(file.path(data_dir, "bp_defense_genes_pangenome.tsv"),
                  show_col_types = FALSE) %>% distinct(genome, sys_id, type)
pa <- d_all %>% distinct(genome, type) %>% mutate(v = 1L) %>%
  pivot_wider(names_from = type, values_from = v, values_fill = 0L) %>% as.data.frame()
rownames(pa) <- pa$genome; pa$genome <- NULL
pa <- pa[g, , drop = FALSE]
dis <- vegdist(pa, method = "jaccard", binary = TRUE)
mantel_run <- function(D) {
  set.seed(1)
  m <- mantel(as.dist(D), dis, method = "spearman", permutations = 9999)
  c(mantel_r = unname(m$statistic), p = m$signif)
}
cat("\nMantel test (defense types present vs tree distance):\n")
print(round(rbind(FastTree = mantel_run(D_ft), IQTREE = mantel_run(D_iq)), 4))

# 7. Do the step 14 lineages (and the India / Sri Lanka groups) stay together on each tree?
#    For each group: how many genomes it has, how many genomes sit under the smallest
#    branch that holds all of them, and whether that branch holds only them (monophyletic).
lin <- read_csv(file.path(data_dir, "bp_lineage_table.csv"), show_col_types = FALSE)
grp <- c(split(lin$genome, lin$lineage),
         list(L3_India     = lin$genome[lin$lineage == "L3" & lin$country == "India"],
              L3_Sri_Lanka = lin$genome[lin$lineage == "L3" & lin$country == "Sri Lanka"]))
clade_check <- function(tree, name) {
  do.call(rbind, lapply(names(grp), function(n) {
    tips <- intersect(grp[[n]], tree$tip.label)
    if (length(tips) < 2) return(NULL)
    node <- getMRCA(tree, tips)
    data.frame(tree = name, group = n, genomes = length(tips),
               smallest_branch_holds = Ntip(extract.clade(tree, node)),
               monophyletic = is.monophyletic(tree, tips))
  }))
}
cat("\nStep 14 lineages on each tree (rooted at the midpoint):\n")
print(rbind(clade_check(tree_ft, "FastTree"), clade_check(tree_iq, "IQ-TREE")),
      row.names = FALSE)

# 8. Figure
fig <- ggplot(pairs, aes(fasttree, iqtree)) +
  geom_point(size = 0.4, alpha = 0.25, colour = "#4C72B0") +
  labs(x = "Pairwise distance, FastTree tree", y = "Pairwise distance, IQ-TREE tree",
       caption = paste0("Each dot = one pair of the ", length(g), " genomes.\n",
                        "The two trees use different length scales. Spearman rho = ",
                        round(rho, 3), ".")) +
  theme_classic(base_size = 8) +
  theme(plot.caption = element_text(size = 6, hjust = 0))
ggsave(file.path(fig_dir, "fig_step18_tree_comparison.png"), fig,
       width = 4, height = 4, dpi = 400)
cat("\nSaved figure to Figures.\n")
