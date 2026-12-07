# fig_step28_spot_content_base.R   (version without ggplot2 / patchwork / ggtree: base R graphics only)
# Is the defense content of the same insertion spot the same in different lineages?
# Looks at the spots with the most defense-carrying RGPs (default: the 4 largest).
#   a: defense types in each spot, % of the defense-carrying RGPs of each lineage that carry the type
#      (squares: % of that lineage's defense-carrying RGPs in the spot that carry the type; the number
#      under each lineage is how many defense-carrying RGPs it has in the spot)
#   b: similarity of the gene content of two RGPs from the same spot (Jaccard index = gene families
#      shared / all gene families of the two RGPs), pairs from the same lineage vs different lineages
#   c: for the defense genes of each spot, in how many lineages their gene family is found
#   Second figure: core tree with a coloured strip showing which genomes carry a defense-carrying
#      RGP in each spot (colour = lineage of the genome)
# Input : pangenome_153/table/<genome>.tsv, bp_defense_genes_pangenome.tsv, bp_core_tree.nwk,
#         bp_lineage_table.csv (searched in all subfolders; REBUILT from the tree if not found)
# Output: Figures/fig_step28_spot_content.png, Figures/fig_step28_spot_tree.png,
#         bp_spot_type_by_lineage.csv, bp_spot_rgp_similarity.csv, bp_spot_defense_families.csv,
#         bp_spot_family_sharing_summary.csv, bp_spot_rgp_sizes.csv (gene families per RGP),
#         bp_spot_rgp_similarity_min5.csv (Jaccard using only RGPs with at least 5 gene families),
#         bp_spot_rgp_overlap.csv (overlap coefficient = shared families / families of the smaller RGP; not size-dependent),
#         bp_spot_lineage_pair_similarity.csv (median similarity for each pair of lineages),
#         bp_lineage_table.csv (only if it was missing)
# Note  : descriptive only, no p-values (RGPs of related genomes are not independent). Same-lineage RGPs
#         are expected to be more alike simply because the genomes are closer relatives. A gene family
#         found in one lineage only may just be rare (see copies in bp_spot_defense_families.csv).
#         Lineages with fewer than 10 genomes (L5, L6) are left out of the comparisons.

# 1. Packages (only the first time something is installed)
for (p in c("ape", "phangorn", "readr", "dplyr", "tidyr")) {
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
}
library(ape); library(readr); library(dplyr); library(tidyr)

data_dir <- "S:/Self Project/bp_defense_atlas"
fig_dir  <- file.path(data_dir, "Figures")
dir.create(fig_dir, showWarnings = FALSE)
n_top_spots      <- 4       # how many spots to study (the ones with the most defense-carrying RGPs)
min_lineage_size <- 10      # lineages with fewer genomes are left out of the comparisons
lineage_source   <- "fasttree"   # "fasttree" = bp_lineage_table.csv (main). "iqtree" = bp_lineage_table_iqtree.csv (check)

# 2. Tree and lineages
tree <- read.tree(file.path(data_dir, "bp_core_tree.nwk"))
tree$node.label <- NULL
tree <- multi2di(tree)
tree <- tryCatch(phangorn::midpoint(tree), error = function(e) tree)   # rooting does not change the lineages

make_lineages <- function(tree, k = 6) {          # same rule as step 14
  cl <- cutree(hclust(as.dist(cophenetic(tree)), method = "average"), k = k)
  rk <- rank(-table(cl), ties.method = "first")   # L1 = biggest lineage
  tibble(genome = names(cl), lineage = paste0("L", rk[as.character(cl)]))
}
lin_file <- if (lineage_source == "iqtree") "^bp_lineage_table_iqtree\\.csv$" else "^bp_lineage_table\\.csv$"
found <- list.files(data_dir, pattern = lin_file, recursive = TRUE, full.names = TRUE)
if (length(found) > 0) {
  cat("Lineage table used:", found[1], "\n")
  lin <- read_csv(found[1], show_col_types = FALSE) %>% select(genome, lineage)
} else if (lineage_source == "fasttree") {
  cat("No bp_lineage_table.csv found: rebuilding the lineages from bp_core_tree.nwk (k = 6, as in step 14)\n")
  lin <- make_lineages(tree, 6)
  write_csv(lin, file.path(data_dir, "bp_lineage_table.csv"))
} else {
  stop("bp_lineage_table_iqtree.csv was not found. Set lineage_source <- \"fasttree\" at the top.")
}
cat("Genomes per lineage:\n"); print(table(lin$lineage))
keep_lin <- names(which(table(lin$lineage) >= min_lineage_size))
cat("Lineages used in the comparisons:", paste(keep_lin, collapse = ", "), "\n")

# 3. Gene tables (family, RGP, spot) and DefenseFinder genes
tabs <- list.files(file.path(data_dir, "pangenome_153", "table"), pattern = "\\.tsv$", full.names = TRUE)
genes <- bind_rows(lapply(tabs, function(f) {
  read_tsv(f, col_select = c(gene, family, RGP, Spot), col_types = cols(.default = "c"),
           show_col_types = FALSE) %>%
    mutate(genome = sub("\\.tsv$", "", basename(f)))
}))
cat("Genome tables:", length(tabs), "  genes:", nrow(genes), "\n")

def_all <- read_tsv(file.path(data_dir, "bp_defense_genes_pangenome.tsv"),
                    col_types = cols(.default = "c"), show_col_types = FALSE) %>%
  filter(match_method == "exact_3prime") %>%
  distinct(pp_gene, sys_id, .keep_all = TRUE) %>%
  select(genome, sys_id, type, pp_gene)
def_g <- def_all %>%
  left_join(select(genes, genome, gene, family, RGP, Spot), by = c("genome", "pp_gene" = "gene")) %>%
  left_join(lin, by = "genome")

# 4. Defense-carrying RGPs (one row per RGP) and the spots to study
drgp <- def_g %>% filter(!is.na(RGP), !is.na(Spot), !is.na(lineage)) %>%
  group_by(genome, RGP, Spot, lineage) %>%
  summarise(types = list(sort(unique(type))), n_systems = n_distinct(sys_id), .groups = "drop")
spots <- drgp %>% count(Spot, sort = TRUE) %>% slice_head(n = n_top_spots) %>% pull(Spot)
cat("\nSpots studied:", paste(spots, collapse = ", "), "\n")
drgp_k <- drgp %>% filter(Spot %in% spots, lineage %in% keep_lin)
N <- drgp_k %>% count(Spot, lineage, name = "n_rgps")
cat("Defense-carrying RGPs per spot and lineage:\n")
print(as.data.frame(pivot_wider(N, names_from = lineage, values_from = n_rgps, values_fill = 0L)))

# 5. Panel a: defense types per spot and lineage
tl <- drgp_k %>% select(genome, RGP, Spot, lineage, types) %>% unnest(types) %>% rename(type = types)
tt <- tl %>% count(Spot, lineage, type, name = "rgps_with_type") %>%
  left_join(N, by = c("Spot", "lineage")) %>%
  mutate(pct = round(100 * rgps_with_type / n_rgps, 1))
write.csv(tt, file.path(data_dir, "bp_spot_type_by_lineage.csv"), row.names = FALSE)
tot_type <- tl %>% count(type, name = "total") %>% arrange(desc(total))
top_types <- tl %>% count(Spot, type) %>% group_by(Spot) %>%
  slice_max(n, n = 6, with_ties = FALSE) %>% ungroup() %>% select(Spot, type)
grid <- merge(top_types, N, by = "Spot")                      # every spot x type x lineage
pa <- grid %>% left_join(select(tt, Spot, lineage, type, rgps_with_type),
                         by = c("Spot", "lineage", "type")) %>%
  mutate(rgps_with_type = ifelse(is.na(rgps_with_type), 0L, rgps_with_type),
         pct = 100 * rgps_with_type / n_rgps,
         xlab = paste0(lineage, "\n", n_rgps))
pa$xlab <- factor(pa$xlab, levels = unique(pa$xlab[order(pa$lineage)]))
pa$type <- factor(pa$type, levels = rev(tot_type$type[tot_type$type %in% pa$type]))
pa$Spot <- factor(pa$Spot, levels = spots)
cat("\nDefense types per spot (% of the defense-carrying RGPs of the lineage), top 6 types:\n")
print(as.data.frame(pa %>% mutate(pct = round(pct)) %>% select(Spot, lineage, type, pct) %>%
        pivot_wider(names_from = lineage, values_from = pct)))

# 6. Panel b: gene-family similarity between RGPs of the same spot (Jaccard index)
target <- drgp_k %>% select(genome, RGP, Spot, lineage)
fam <- genes %>% filter(!is.na(RGP), !is.na(family)) %>% select(genome, RGP, family) %>%
  inner_join(target, by = c("genome", "RGP")) %>%
  distinct(genome, RGP, Spot, lineage, family)
jac <- bind_rows(lapply(spots, function(s) {
  f   <- fam %>% filter(Spot == s) %>% mutate(id = paste(genome, RGP, sep = "|"))
  ids <- f %>% distinct(id, genome, lineage)
  ri  <- match(f$id, ids$id); ci <- as.integer(factor(f$family))
  M   <- matrix(0, nrow(ids), max(ci)); M[cbind(ri, ci)] <- 1
  inter <- tcrossprod(M); sz <- diag(inter)
  J   <- inter / (outer(sz, sz, "+") - inter)
  ut  <- which(upper.tri(J), arr.ind = TRUE)
  tibble(Spot = s, a = ids$genome[ut[, 1]], b = ids$genome[ut[, 2]],
         la = ids$lineage[ut[, 1]], lb = ids$lineage[ut[, 2]], jaccard = J[ut],
         size_a = sz[ut[, 1]], size_b = sz[ut[, 2]],
         overlap = inter[ut] / pmin(sz[ut[, 1]], sz[ut[, 2]])) %>%
    filter(a != b) %>%
    mutate(comparison = ifelse(la == lb, "Same lineage", "Different lineages"))
}))
sim <- jac %>% group_by(Spot, comparison) %>%
  summarise(n_pairs = n(), median = round(median(jaccard), 3),
            q25 = round(quantile(jaccard, 0.25), 3), q75 = round(quantile(jaccard, 0.75), 3),
            .groups = "drop")
write.csv(sim, file.path(data_dir, "bp_spot_rgp_similarity.csv"), row.names = FALSE)
cat("\nJaccard index between RGPs of the same spot (1 = identical gene families, 0 = none shared):\n")
print(as.data.frame(sim))
# RGP size (number of gene families per RGP) by spot and lineage, and the Jaccard index again using only
# pairs in which BOTH RGPs have at least min_fam gene families (very small RGPs give Jaccard values of 0 or 1)
min_fam <- 5
rgp_size <- fam %>% count(genome, RGP, Spot, lineage, name = "n_families")
size_sum <- rgp_size %>% group_by(Spot, lineage) %>%
  summarise(n_rgps = n(), median = median(n_families), q25 = quantile(n_families, 0.25),
            q75 = quantile(n_families, 0.75), min = min(n_families), max = max(n_families), .groups = "drop")
write.csv(size_sum, file.path(data_dir, "bp_spot_rgp_sizes.csv"), row.names = FALSE)
cat("\nNumber of gene families per RGP, by spot and lineage:\n"); print(as.data.frame(size_sum))
sim_big <- jac %>% filter(size_a >= min_fam, size_b >= min_fam) %>% group_by(Spot, comparison) %>%
  summarise(n_pairs = n(), median = round(median(jaccard), 3),
            q25 = round(quantile(jaccard, 0.25), 3), q75 = round(quantile(jaccard, 0.75), 3), .groups = "drop")
write.csv(sim_big, file.path(data_dir, "bp_spot_rgp_similarity_min5.csv"), row.names = FALSE)
cat("\nJaccard index using only pairs where both RGPs have at least", min_fam, "gene families:\n"); print(as.data.frame(sim_big))
# Do Aristaios, Taranis and Thoeris sit in the same RGPs? (spot_1; counts of defense-carrying RGPs)
trio <- c("Aristaios", "Taranis", "Thoeris")
if ("spot_1" %in% spots) {
  tr <- drgp_k %>% filter(Spot == "spot_1") %>%
    mutate(n_trio = sapply(types, function(x) sum(trio %in% x)))
  cat("\nspot_1: number of the three types (Aristaios, Taranis, Thoeris) in one defense-carrying RGP, by lineage:\n")
  print(as.data.frame(table(lineage = tr$lineage, n_of_the_three_types = tr$n_trio)))
}
# Overlap coefficient = gene families shared by two RGPs / gene families of the SMALLER RGP.
# It does not fall when one RGP is much bigger than the other (Jaccard does), so it is a size-free check.
ovl <- jac %>% group_by(Spot, comparison) %>%
  summarise(n_pairs = n(), median = round(median(overlap), 3),
            q25 = round(quantile(overlap, 0.25), 3), q75 = round(quantile(overlap, 0.75), 3), .groups = "drop")
write.csv(ovl, file.path(data_dir, "bp_spot_rgp_overlap.csv"), row.names = FALSE)
cat("\nOverlap coefficient (shared families / families of the smaller RGP; 1 = the smaller RGP is fully inside the other):\n")
print(as.data.frame(ovl))
# Median Jaccard and median overlap for every pair of lineages (which lineages hold alike RGPs at a spot?)
lin_pair <- jac %>% mutate(l1 = pmin(la, lb), l2 = pmax(la, lb)) %>%
  filter(la %in% keep_lin, lb %in% keep_lin) %>%
  group_by(Spot, l1, l2) %>%
  summarise(n_pairs = n(), median_jaccard = round(median(jaccard), 3),
            median_overlap = round(median(overlap), 3),
            share_identical = round(mean(jaccard == 1), 3), .groups = "drop")
write.csv(lin_pair, file.path(data_dir, "bp_spot_lineage_pair_similarity.csv"), row.names = FALSE)
cat("\nMedian similarity for each pair of lineages (share_identical = share of RGP pairs with identical gene families):\n")
print(as.data.frame(lin_pair))
jac$Spot <- factor(jac$Spot, levels = spots)
jac$comparison <- factor(jac$comparison, levels = c("Same lineage", "Different lineages"))

# 7. Panel c: are the defense gene families of a spot found in several lineages?
dfam <- def_g %>% filter(!is.na(family)) %>%
  semi_join(target, by = c("genome", "RGP")) %>%
  group_by(genome, pp_gene, family, Spot, lineage) %>%
  summarise(type = paste(sort(unique(type)), collapse = "; "), .groups = "drop")
fam_tab <- dfam %>% group_by(Spot, family) %>%
  summarise(type = names(sort(table(type), decreasing = TRUE))[1],
            copies = n(), n_lineages = n_distinct(lineage),
            lineages = paste(sort(unique(lineage)), collapse = ","), .groups = "drop") %>%
  arrange(Spot, desc(copies))
write.csv(fam_tab, file.path(data_dir, "bp_spot_defense_families.csv"), row.names = FALSE)
share <- fam_tab %>% group_by(Spot, n_lineages) %>%
  summarise(families = n(), copies = sum(copies), .groups = "drop") %>%
  group_by(Spot) %>% mutate(pct_copies = round(100 * copies / sum(copies), 1)) %>% ungroup()
write.csv(share, file.path(data_dir, "bp_spot_family_sharing_summary.csv"), row.names = FALSE)
cat("\nDefense gene families by number of lineages in which they are found (copies = genes):\n")
print(as.data.frame(share))
share$Spot <- factor(share$Spot, levels = rev(spots))
share$n_lineages <- factor(share$n_lineages, levels = seq_along(keep_lin),
                           labels = paste0(seq_along(keep_lin), ifelse(seq_along(keep_lin) == 1, " lineage", " lineages")))

# 8. Figure 1 (a, b, c), base R graphics
cmp_cols <- c("Same lineage" = "#10345E", "Different lineages" = "#D55E00")
fam_cols <- c("#D6E4F0", "#7FB0D8", "#2F7FB9", "#10345E")[seq_along(keep_lin)]
heat <- colorRampPalette(c("#F2F2F2", "#D55E00"))(101)
png(file.path(fig_dir, "fig_step28_spot_content.png"), width = 7.2, height = 6.6, units = "in", res = 300)
layout(matrix(c(1, 2, 3, 4, 5, 5, 6, 6), nrow = 2, byrow = TRUE), heights = c(1.25, 1))
par(cex = 0.6)
# panel a: one heatmap per spot
for (k in seq_along(spots)) {
  s <- spots[k]
  d <- pa[pa$Spot == s, ]
  tps <- rev(levels(droplevels(d$type)))               # most frequent type first (top row)
  lns <- keep_lin
  par(mar = c(3.2, 6.4, 2.2, 0.4))
  plot(NA, xlim = c(0, length(lns)), ylim = c(0, length(tps)), axes = FALSE, xlab = "", ylab = "",
       xaxs = "i", yaxs = "i")
  for (i in seq_along(tps)) for (j in seq_along(lns)) {
    r <- d[d$type == tps[i] & d$lineage == lns[j], ]
    v <- if (nrow(r) == 0) 0 else r$pct[1]
    y <- length(tps) - i
    rect(j - 1, y, j, y + 1, col = heat[round(v) + 1], border = "white", lwd = 1.5)
    text(j - 0.5, y + 0.5, round(v), col = ifelse(v > 55, "white", "black"), cex = 0.95)
  }
  text(rep(-0.05, length(tps)), length(tps) - seq_along(tps) + 0.5, tps, adj = 1, xpd = NA, cex = 1)
  nn <- sapply(lns, function(l) { z <- N$n_rgps[N$Spot == s & N$lineage == l]; if (length(z)) z else 0 })
  text(seq_along(lns) - 0.5, -0.35, paste0(lns, "\n", nn), xpd = NA, cex = 0.95, adj = c(0.5, 1))
  mtext(s, side = 3, line = 0.4, font = 2, cex = 0.9)
  if (k == 1) mtext("a", side = 3, line = 0.6, adj = -0.75, font = 2, cex = 1.3, xpd = NA)
}
# panel b: Jaccard index, same vs different lineage
par(mar = c(3, 5.4, 2.2, 0.8))
plot(NA, xlim = c(0.4, length(spots) + 0.6), ylim = c(0, max(jac$jaccard) * 1.05), axes = FALSE,
     xlab = "", ylab = "Jaccard index of gene families\nshared by two RGPs")
axis(1, at = seq_along(spots), labels = spots, tick = FALSE, line = -0.8)
axis(2, las = 1)
set.seed(1)
for (k in seq_along(spots)) for (cm in names(cmp_cols)) {
  v <- jac$jaccard[jac$Spot == spots[k] & jac$comparison == cm]
  xc <- k + ifelse(cm == "Same lineage", -0.2, 0.2)
  points(xc + runif(length(v), -0.14, 0.14), v, pch = 16, cex = 0.25, col = adjustcolor(cmp_cols[cm], 0.2))
  segments(xc - 0.17, median(v), xc + 0.17, median(v), lwd = 2.5)
}
legend("top", inset = c(0, -0.1), legend = names(cmp_cols), pch = 16, col = cmp_cols, bty = "n", horiz = TRUE, cex = 1, xpd = NA)
mtext("b", side = 3, line = 0, adj = -0.2, font = 2, cex = 1.3, xpd = NA)
# panel c: lineages sharing each defense gene family
par(mar = c(6, 4.2, 1.2, 0.8))
mat <- sapply(spots, function(s) sapply(seq_along(keep_lin), function(i) {
  z <- share$pct_copies[share$Spot == s & share$n_lineages == paste0(i, ifelse(i == 1, " lineage", " lineages"))]
  if (length(z)) z else 0 }))
colnames(mat) <- spots
bp <- barplot(mat[, rev(seq_along(spots)), drop = FALSE], horiz = TRUE, col = fam_cols, border = "white", las = 1,
              xlim = c(0, 100), xlab = "% of the spot's defense genes (gene family found in ...)", names.arg = rev(spots))
cs <- apply(mat[, rev(seq_along(spots)), drop = FALSE], 2, cumsum)
for (j in seq_len(ncol(cs))) for (i in seq_len(nrow(cs))) {
  v <- mat[i, rev(seq_along(spots))[j]]
  if (v >= 8) text(cs[i, j] - v / 2, bp[j], round(v), col = ifelse(i == 1, "black", "white"), cex = 0.95)
}
us <- par("usr")
legend(x = mean(us[1:2]), y = us[3] - diff(us[3:4]) * 0.22, xjust = 0.5, yjust = 1,
       legend = paste(seq_along(keep_lin), ifelse(seq_along(keep_lin) == 1, "lineage", "lineages")),
       fill = fam_cols, border = NA, bty = "n", horiz = TRUE, cex = 0.9, xpd = NA)
mtext("c", side = 3, line = 0, adj = -0.2, font = 2, cex = 1.3, xpd = NA)
invisible(dev.off())

# 9. Figure 2: core tree + strip (colour = lineage of the genome, grey = no defense-carrying RGP in the spot)
lin_cols <- c(L1 = "#E69F00", L2 = "#009E73", L3 = "#56B4E9", L4 = "#0072B2", L5 = "#CC79A7", L6 = "#D55E00")
n_tip <- length(tree$tip.label)
xmax  <- max(node.depth.edgelength(tree))
tl    <- lin$lineage[match(tree$tip.label, lin$genome)]
png(file.path(fig_dir, "fig_step28_spot_tree.png"), width = 5, height = 7.5, units = "in", res = 300)
par(mar = c(5, 1, 5, 1))
plot(tree, show.tip.label = FALSE, edge.width = 0.5, x.lim = c(0, xmax * 1.55), y.lim = c(0.5, n_tip + 0.5))
# plot.phylo does not draw tip i at height i, so ask it where each tip really is (otherwise the strips would be shuffled)
ytip <- get("last_plot.phylo", envir = .PlotPhyloEnv)$yy[seq_len(n_tip)]
w <- xmax * 0.1; x0 <- xmax * 1.08
cols_list <- c(list(Lineage = tl), lapply(setNames(spots, spots), function(s) {
  has <- unique(drgp$genome[drgp$Spot == s]); ifelse(tree$tip.label %in% has, tl, NA) }))
for (m in seq_along(cols_list)) {
  v <- cols_list[[m]]
  rect(x0 + (m - 1) * w, ytip - 0.5, x0 + m * w, ytip + 0.5,
       col = ifelse(is.na(v), "grey92", lin_cols[v]), border = NA)
  text(x0 + (m - 0.5) * w, n_tip + 1.2, names(cols_list)[m], srt = 90, adj = 0, xpd = NA, cex = 0.8)
}
legend("bottomleft", inset = c(0, -0.09), legend = c(names(lin_cols), "no RGP"),
       fill = c(lin_cols, "grey92"), border = NA, bty = "n", ncol = 4, cex = 0.7, xpd = NA)
invisible(dev.off())

cat("\nDone. Figures:\n  ", file.path(fig_dir, "fig_step28_spot_content.png"),
    "\n  ", file.path(fig_dir, "fig_step28_spot_tree.png"), "\n")
