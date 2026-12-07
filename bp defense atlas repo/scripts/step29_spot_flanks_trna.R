# step29_spot_flanks_trna.R   (readr + dplyr only)
# What sits at the two ends of the RGPs of the four spots (spot_1, spot_16, spot_28, spot_29)?
#   Part 1 (always runs): for every RGP, the gene family just before it and just after it on the contig
#          (the "border" families that define the insertion spot), with partition (persistent/shell/cloud),
#          RGP length, and whether the RGP carries a defense system.
#   Part 2 (runs only if the folder bp_trna_aragorn exists): tRNA genes found by ARAGORN inside each RGP
#          or within 5,000 bp of its ends. Used to compare the spots with the tRNA-associated phage
#          integration hotspots of Khrongsee et al. 2024.
# Input : pangenome_153/table/<genome>.tsv, bp_defense_genes_pangenome.tsv,
#         bp_lineage_table.csv (searched in all subfolders), bp_trna_aragorn/<genome>.txt (optional)
# Output: bp_spot_flanks_by_rgp.csv (one row per RGP, all spots), bp_spot_border_families.csv,
#         bp_spot_border_pairs.csv, bp_spot_trna_summary.csv (only with the ARAGORN files)
# Note  : descriptive only. A tRNA near an RGP end does not prove that the RGP integrated at that tRNA.

for (p in c("readr", "dplyr")) {
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
}
library(readr); library(dplyr)

data_dir    <- "S:/Self Project/bp_defense_atlas"
spots_study <- c("spot_1", "spot_16", "spot_28", "spot_29")
trna_dir    <- file.path(data_dir, "bp_trna_aragorn")
window_bp   <- 5000      # a tRNA this close to an RGP end (outside the RGP) counts as "at the edge"

# 1. Lineages
found <- list.files(data_dir, pattern = "^bp_lineage_table\\.csv$", recursive = TRUE, full.names = TRUE)
if (length(found) == 0) stop("bp_lineage_table.csv not found. Run fig_step28_spot_content_base.R first.")
lin <- read_csv(found[1], show_col_types = FALSE) %>% select(genome, lineage)

# 2. Border genes of every RGP, genome by genome
tabs <- list.files(file.path(data_dir, "pangenome_153", "table"), pattern = "\\.tsv$", full.names = TRUE)
one_genome <- function(f) {
  g <- read_tsv(f, col_select = c(contig, start, stop, gene, family, partition, RGP, Spot),
                col_types = cols(.default = "c"), show_col_types = FALSE)
  g$start <- as.numeric(g$start); g$stop <- as.numeric(g$stop)
  g <- g[order(g$contig, g$start), ]
  genome <- sub("\\.tsv$", "", basename(f))
  in_rgp <- which(!is.na(g$RGP) & g$RGP != "")
  if (length(in_rgp) == 0) return(NULL)
  key <- paste(g$contig[in_rgp], g$RGP[in_rgp], sep = "||")
  rows <- lapply(split(in_rgp, key), function(ii) {
    i1 <- min(ii); i2 <- max(ii)
    sp <- unique(g$Spot[ii][!is.na(g$Spot[ii]) & g$Spot[ii] != ""])
    lf <- if (i1 > 1 && g$contig[i1 - 1] == g$contig[i1]) i1 - 1 else NA
    rt <- if (i2 < nrow(g) && g$contig[i2 + 1] == g$contig[i2]) i2 + 1 else NA
    data.frame(genome = genome, contig = g$contig[i1], RGP = g$RGP[i1],
               Spot = if (length(sp)) sp[1] else NA_character_,
               rgp_start = min(g$start[ii]), rgp_end = max(g$stop[ii]), rgp_genes = length(ii),
               left_family = if (is.na(lf)) NA else g$family[lf],
               left_partition = if (is.na(lf)) NA else g$partition[lf],
               left_gene = if (is.na(lf)) NA else g$gene[lf],
               left_gap_bp = if (is.na(lf)) NA else min(g$start[ii]) - g$stop[lf],
               right_family = if (is.na(rt)) NA else g$family[rt],
               right_partition = if (is.na(rt)) NA else g$partition[rt],
               right_gene = if (is.na(rt)) NA else g$gene[rt],
               right_gap_bp = if (is.na(rt)) NA else g$start[rt] - max(g$stop[ii]),
               stringsAsFactors = FALSE)
  })
  bind_rows(rows)
}
rgp <- bind_rows(lapply(tabs, one_genome)) %>% mutate(rgp_len_bp = rgp_end - rgp_start + 1)
cat("RGPs in all genomes:", nrow(rgp), "  in a spot:", sum(!is.na(rgp$Spot)), "\n")

# 3. Does the RGP carry a defense system? Which lineage is the genome in?
def_all <- read_tsv(file.path(data_dir, "bp_defense_genes_pangenome.tsv"),
                    col_select = c(genome, type, match_method, RGP), col_types = cols(.default = "c"),
                    show_col_types = FALSE) %>%
  filter(match_method == "exact_3prime", !is.na(RGP), RGP != "") %>%
  group_by(genome, RGP) %>% summarise(defense_types = paste(sort(unique(type)), collapse = ";"), .groups = "drop")
rgp <- rgp %>% left_join(def_all, by = c("genome", "RGP")) %>% left_join(lin, by = "genome")

# 4. Part 1 summaries for the four spots
sp <- rgp %>% filter(Spot %in% spots_study)
sp$border_pair <- ifelse(is.na(sp$left_family) | is.na(sp$right_family), NA_character_,
                         paste(pmin(sp$left_family, sp$right_family), pmax(sp$left_family, sp$right_family), sep = " | "))
cat("\n=== Part 1: border gene families of the four spots ===\n")
cat("(left and right are relative to the contig; the strand can differ between genomes, so the two\n",
    "borders are treated as a pair without order)\n", sep = "")
bf <- bind_rows(
  sp %>% transmute(Spot, genome, RGP, family = left_family, partition = left_partition, gene = left_gene),
  sp %>% transmute(Spot, genome, RGP, family = right_family, partition = right_partition, gene = right_gene)) %>%
  filter(!is.na(family)) %>%
  group_by(Spot, family) %>%
  summarise(n_rgps = n_distinct(paste(genome, RGP)), partition = names(sort(table(partition), decreasing = TRUE))[1],
            example_genome = first(genome), example_gene = first(gene), .groups = "drop") %>%
  left_join(sp %>% count(Spot, name = "rgps_in_spot"), by = "Spot") %>%
  mutate(pct_of_spot_rgps = round(100 * n_rgps / rgps_in_spot, 1)) %>%
  arrange(Spot, desc(n_rgps))
write.csv(bf, file.path(data_dir, "bp_spot_border_families.csv"), row.names = FALSE)
bp <- sp %>% filter(!is.na(border_pair)) %>% count(Spot, border_pair, name = "n_rgps") %>% arrange(Spot, desc(n_rgps))
write.csv(bp, file.path(data_dir, "bp_spot_border_pairs.csv"), row.names = FALSE)
for (s in spots_study) {
  x <- sp %>% filter(Spot == s)
  cat("\n", s, ": ", nrow(x), " RGPs in ", n_distinct(x$genome), " genomes; RGP length median ",
      median(x$rgp_len_bp), " bp (range ", min(x$rgp_len_bp), "-", max(x$rgp_len_bp), "); ",
      sum(!is.na(x$defense_types)), " carry a defense system\n", sep = "")
  cat("  Most common border families (n of the spot's RGPs that have it at either end):\n")
  print(as.data.frame(bf %>% filter(Spot == s) %>% slice_head(n = 4) %>%
                        select(family, partition, n_rgps, pct_of_spot_rgps, example_genome, example_gene)), row.names = FALSE)
  cat("  Most common border PAIRS:\n")
  print(as.data.frame(bp %>% filter(Spot == s) %>% slice_head(n = 3) %>% select(border_pair, n_rgps)), row.names = FALSE)
}
write.csv(rgp, file.path(data_dir, "bp_spot_flanks_by_rgp.csv"), row.names = FALSE)

# 5. Part 2: tRNA genes near the RGPs (only if the ARAGORN files exist)
if (!dir.exists(trna_dir) || length(list.files(trna_dir, pattern = "\\.txt$")) == 0) {
  cat("\nPart 2 skipped: folder bp_trna_aragorn not found (see the ARAGORN step in the README).\n")
} else {
  parse_aragorn <- function(f) {
    x <- readLines(f, warn = FALSE); contig <- NA; out <- list()
    for (ln in x) {
      if (startsWith(ln, ">")) { contig <- sub("^>\\s*(\\S+).*", "\\1", ln); next }
      m <- regmatches(ln, regexec("^\\s*[0-9]+\\s+(\\S+)\\s+c?\\[\\s*(-?[0-9]+)\\s*,\\s*(-?[0-9]+)\\s*\\]\\s+[0-9]+\\s*(\\(([A-Za-z,?]+)\\))?", ln))[[1]]
      if (length(m) >= 4) {
        ac <- if (length(m) >= 6 && !is.na(m[6])) m[6] else ""
        a <- as.numeric(m[3]); b <- as.numeric(m[4])
        out[[length(out) + 1]] <- data.frame(contig = contig, trna = if (nzchar(ac)) paste0(m[2], "(", ac, ")") else m[2],
                                             t_start = min(a, b), t_end = max(a, b), stringsAsFactors = FALSE)
      }
    }
    if (length(out)) bind_rows(out) else NULL
  }
  tr_files <- list.files(trna_dir, pattern = "\\.txt$", full.names = TRUE)
  tr <- bind_rows(lapply(tr_files, function(f) {
    z <- parse_aragorn(f); if (is.null(z)) return(NULL); z$genome <- sub("\\.txt$", "", basename(f)); z }))
  if (nrow(tr) == 0) stop("No tRNA lines could be read from the ARAGORN files. Paste the first 12 lines of one file to Claude.")
  cat("\ntRNA genes read:", nrow(tr), "in", n_distinct(tr$genome), "genomes (median",
      median(table(tr$genome)), "per genome)\n")
  tr_by <- split(tr, tr$genome)
  has_file <- sub("\\.txt$", "", basename(tr_files))
  cat("Genomes with an ARAGORN file:", length(has_file), "of", n_distinct(rgp$genome), "\n")
  near <- function(r) {
    if (!(r["genome"] %in% has_file)) return(c(NA, NA))        # no file: unknown, not "no tRNA"
    t <- tr_by[[r["genome"]]]
    if (is.null(t)) return(c("", ""))                           # file read, no tRNA lines in it
    t <- t[t$contig == r["contig"], ]
    s <- as.numeric(r["rgp_start"]); e <- as.numeric(r["rgp_end"])
    inside <- t$t_end >= s & t$t_start <= e
    edge <- !inside & ((t$t_end >= s - window_bp & t$t_start < s) | (t$t_start <= e + window_bp & t$t_end > e))
    c(paste(sort(unique(t$trna[inside])), collapse = ";"), paste(sort(unique(t$trna[edge])), collapse = ";"))
  }
  nr <- t(apply(rgp[, c("genome", "contig", "rgp_start", "rgp_end")], 1, near))
  rgp$trna_inside_rgp <- nr[, 1]; rgp$trna_at_edge <- nr[, 2]
  write.csv(rgp, file.path(data_dir, "bp_spot_flanks_by_rgp.csv"), row.names = FALSE)
  rgp$group <- ifelse(rgp$Spot %in% spots_study, rgp$Spot, "all other RGPs")
  summ <- rgp %>% filter(!is.na(trna_at_edge)) %>% group_by(group) %>%
    summarise(n_rgps = n(), pct_trna_at_edge = round(100 * mean(nzchar(trna_at_edge)), 1),
              pct_trna_inside = round(100 * mean(nzchar(trna_inside_rgp)), 1), .groups = "drop")
  write.csv(summ, file.path(data_dir, "bp_spot_trna_summary.csv"), row.names = FALSE)
  cat("\n=== Part 2: tRNA genes within ", window_bp, " bp of an RGP end, or inside the RGP ===\n", sep = "")
  print(as.data.frame(summ), row.names = FALSE)
  for (s in spots_study) {
    z <- rgp %>% filter(group == s, !is.na(trna_at_edge), nzchar(trna_at_edge))
    cat("\n", s, " - tRNAs at the edge (n of the spot's RGPs):\n", sep = "")
    if (nrow(z) == 0) { cat("  none\n"); next }
    print(head(sort(table(unlist(strsplit(z$trna_at_edge, ";"))), decreasing = TRUE), 4))
  }
}
cat("\nDone. Tables written in", data_dir, "\n")
