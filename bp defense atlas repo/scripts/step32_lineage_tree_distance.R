# step32_lineage_tree_distance.R   (ape + readr + dplyr)
# How far apart are the lineages on the core tree?
#   For every pair of lineages (and each lineage with itself): the median and the middle half (25% to 75%)
#   of the tree distances between genomes. Tree distance = patristic distance, the sum of the branch lengths
#   on the path between two genomes along the FastTree core tree (substitutions per site).
#   Used in the Results to say that the sharing patterns of the spots do not simply follow tree distance.
# Input : bp_core_tree.nwk, bp_lineage_table.csv (searched in all subfolders; made by script 14 or 28)
# Output: bp_lineage_tree_distance.csv (one row per pair of lineages), printed matrix of medians
# Note  : descriptive only. Lineages with fewer than 10 genomes (L5, L6) are left out, as in script 28.
#         Rooting does not change patristic distances.

for (p in c("ape", "readr", "dplyr")) {
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
}
library(ape); library(readr); library(dplyr)

data_dir         <- "S:/Self Project/bp_defense_atlas"
min_lineage_size <- 10

tree <- read.tree(file.path(data_dir, "bp_core_tree.nwk"))
d <- cophenetic(tree)                       # distance between every pair of genomes
found <- list.files(data_dir, pattern = "^bp_lineage_table\\.csv$", recursive = TRUE, full.names = TRUE)
if (length(found) == 0) stop("bp_lineage_table.csv not found. Run fig_step28_spot_content_base.R first.")
lin <- read_csv(found[1], show_col_types = FALSE) %>% select(genome, lineage)
lin <- lin[lin$genome %in% rownames(d), ]
cat("Genomes in the tree:", nrow(d), "  with a lineage:", nrow(lin), "\n")
print(table(lin$lineage))
keep <- names(which(table(lin$lineage) >= min_lineage_size))
cat("Lineages used:", paste(keep, collapse = ", "), "\n")

res <- list()
for (i in seq_along(keep)) for (j in i:length(keep)) {
  a <- lin$genome[lin$lineage == keep[i]]; b <- lin$genome[lin$lineage == keep[j]]
  m <- d[a, b, drop = FALSE]
  v <- if (i == j) m[upper.tri(m)] else as.vector(m)     # same lineage: each pair once
  q <- quantile(v, c(0.25, 0.5, 0.75))
  res[[length(res) + 1]] <- data.frame(lineage_a = keep[i], lineage_b = keep[j], n_pairs = length(v),
    median = round(q[2], 3), q25 = round(q[1], 3), q75 = round(q[3], 3))
}
res <- bind_rows(res)
write.csv(res, file.path(data_dir, "bp_lineage_tree_distance.csv"), row.names = FALSE)
cat("\nMedian tree distance between genomes (rows and columns = lineages):\n")
mm <- matrix(NA, length(keep), length(keep), dimnames = list(keep, keep))
for (k in seq_len(nrow(res))) { mm[res$lineage_a[k], res$lineage_b[k]] <- res$median[k]; mm[res$lineage_b[k], res$lineage_a[k]] <- res$median[k] }
print(mm)
cat("\nAll pairs with the middle half:\n"); print(as.data.frame(res), row.names = FALSE)
cat("\nDone. Table written in", data_dir, "\n")
