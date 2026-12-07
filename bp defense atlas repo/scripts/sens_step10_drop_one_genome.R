# sens_step10_drop_one_genome.R
# Sensitivity check: do the step 8 and step 9 results change if one genome is left out?
#   1. Mantel test (tree distance vs difference in defense content), all genomes vs without it
#   2. Defense-carrying RGPs per spot (hotspots), all genomes vs without it
# Input : bp_core_tree.nwk, bp_defense_genes_pangenome.tsv, pangenome_153/summarize_spots.tsv
# Output: printed in the Console (no figure)
# Note  : descriptive check; the genome's own RGP counts per spot are not in these files,
#         so the % of a spot's RGPs is shown with the spot's RGP total unchanged.

# 1. Install any missing packages (only the first time)
for (p in c("ape", "vegan", "dplyr", "tidyr", "readr")) {
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
}
library(ape); library(vegan); library(dplyr); library(tidyr); library(readr)

data_dir <- "S:/Self Project/bp_defense_atlas"
drop_id  <- "GCA_038448705.1"      # <- the genome to leave out (change to test another)

tree <- read.tree(file.path(data_dir, "bp_core_tree.nwk"))
tree$node.label <- NULL
d_all <- read_tsv(file.path(data_dir, "bp_defense_genes_pangenome.tsv"),
                  show_col_types = FALSE)
spots <- read_tsv(file.path(data_dir, "pangenome_153", "summarize_spots.tsv"),
                  show_col_types = FALSE)

# 2. Mantel test, the same way as step 8 (Spearman, Jaccard, 9999 permutations)
mantel_run <- function(tree, d) {
  d  <- distinct(d, genome, sys_id, type)
  pa <- d %>% distinct(genome, type) %>% mutate(v = 1L) %>%
    pivot_wider(names_from = type, values_from = v, values_fill = 0L) %>%
    as.data.frame()
  rownames(pa) <- pa$genome; pa$genome <- NULL
  pa  <- pa[intersect(tree$tip.label, rownames(pa)), , drop = FALSE]
  tr  <- keep.tip(tree, rownames(pa))
  pat <- cophenetic.phylo(tr)[rownames(pa), rownames(pa)]
  dis <- vegdist(pa, method = "jaccard", binary = TRUE)
  set.seed(1)
  m <- mantel(as.dist(pat), dis, method = "spearman", permutations = 9999)
  c(genomes = nrow(pa), mantel_r = unname(m$statistic), p = m$signif)
}
res <- rbind(all     = mantel_run(tree, d_all),
             without = mantel_run(drop.tip(tree, drop_id), filter(d_all, genome != drop_id)))
cat("\nMantel test:\n"); print(round(res, 4))

# 3. Hotspots: defense-carrying RGPs per spot, with and without the genome
g <- d_all %>% filter(match_method == "exact_3prime") %>%
  distinct(pp_gene, .keep_all = TRUE)
per_spot <- function(gg) gg %>% filter(!is.na(Spot)) %>%
  group_by(spot = Spot) %>% summarise(rgp_def = n_distinct(RGP), .groups = "drop") %>%
  arrange(desc(rgp_def))
a <- per_spot(g)
b <- per_spot(filter(g, genome != drop_id))
cat("\nSpots holding defense:", nrow(a), "->", nrow(b), "of", nrow(spots), "\n")
cat("RGPs in spots carrying defense:", sum(a$rgp_def), "->", sum(b$rgp_def), "\n")
cat("Top 8 spots in the same order:", identical(a$spot[1:8], b$spot[1:8]), "\n")
cat("\nSpots whose count changed:\n")
print(as.data.frame(
  full_join(a, b, by = "spot", suffix = c("_all", "_without")) %>%
    left_join(select(spots, spot, nb_rgp), by = "spot") %>%
    filter(is.na(rgp_def_without) | rgp_def_all != rgp_def_without) %>%
    mutate(pct_all     = round(100 * rgp_def_all / nb_rgp, 1),
           pct_without = round(100 * rgp_def_without / nb_rgp, 1))))
