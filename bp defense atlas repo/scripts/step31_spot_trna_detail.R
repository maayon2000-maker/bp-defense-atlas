# step31_spot_trna_detail.R   (readr + dplyr only)
# Which tRNA gene lies next to the RGPs of spot_1 and spot_29, and is it the same position every time?
#   For each RGP of the four spots: every tRNA gene (ARAGORN) inside the RGP, overlapping its ends, or
#   within 5,000 bp of it, with its side (left or right on the contig), distance in bp, strand, and the
#   border gene family on that same side.
#   Printed: for spot_1 and spot_29 the main tRNA, how many copies of it the genome has, on which side and
#   next to which border family it sits, and the distance; the tRNAs inside or overlapping the RGP;
#   for spot_16 and spot_28 the distance to the nearest tRNA of any kind.
# Input : bp_spot_flanks_by_rgp.csv (written by step29_spot_flanks_trna.R), bp_trna_aragorn/<genome>.txt
# Output: bp_spot_trna_detail.csv (one row per RGP and nearby tRNA), bp_spot_trna_nearest.csv (nearest tRNA per RGP)
# Note  : descriptive only. "Same type" (same anticodon) is not "same gene": a genome has several.

for (p in c("readr", "dplyr")) {
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
}
library(readr); library(dplyr)

data_dir   <- "S:/Self Project/bp_defense_atlas"
spots_trna <- c("spot_1", "spot_29")
spots_none <- c("spot_16", "spot_28")
window_bp  <- 5000

rgp <- read_csv(file.path(data_dir, "bp_spot_flanks_by_rgp.csv"), show_col_types = FALSE) %>%
  filter(Spot %in% c(spots_trna, spots_none)) %>%
  select(genome, contig, RGP, Spot, rgp_start, rgp_end, left_family, right_family)
cat("RGPs read:", nrow(rgp), "\n")

# tRNAs from ARAGORN (name, strand, start, end, anticodon)
parse_aragorn <- function(f) {
  x <- readLines(f, warn = FALSE); contig <- NA; out <- list()
  for (ln in x) {
    if (startsWith(ln, ">")) { contig <- sub("^>\\s*(\\S+).*", "\\1", ln); next }
    m <- regmatches(ln, regexec("^\\s*[0-9]+\\s+(\\S+)\\s+(c?)\\[\\s*(-?[0-9]+)\\s*,\\s*(-?[0-9]+)\\s*\\]\\s+[0-9]+\\s*(\\(([A-Za-z,?]+)\\))?", ln))[[1]]
    if (length(m) >= 5) {
      ac <- if (length(m) >= 7 && !is.na(m[7])) m[7] else ""
      a <- as.numeric(m[4]); b <- as.numeric(m[5])
      out[[length(out) + 1]] <- data.frame(contig = contig,
        trna = if (nzchar(ac)) paste0(m[2], "(", ac, ")") else m[2],
        strand = if (m[3] == "c") "-" else "+", t_start = min(a, b), t_end = max(a, b), stringsAsFactors = FALSE)
    }
  }
  if (length(out)) bind_rows(out) else NULL
}
files <- list.files(file.path(data_dir, "bp_trna_aragorn"), pattern = "\\.txt$", full.names = TRUE)
if (length(files) == 0) stop("bp_trna_aragorn not found. Run run_aragorn_all.sh first.")
tr <- bind_rows(lapply(files, function(f) {
  z <- parse_aragorn(f); if (is.null(z)) return(NULL); z$genome <- sub("\\.txt$", "", basename(f)); z }))
tr_by <- split(tr, tr$genome)
cat("tRNA genes read:", nrow(tr), "\n")

# every tRNA near each RGP (relation: left, right, inside, overlaps_left_end, overlaps_right_end)
rows <- list(); near <- list()
for (i in seq_len(nrow(rgp))) {
  r <- rgp[i, ]
  t <- tr_by[[r$genome]]
  if (is.null(t)) next
  t <- t[t$contig == r$contig, ]
  if (nrow(t) == 0) next
  rel <- ifelse(t$t_end < r$rgp_start, "left",
         ifelse(t$t_start > r$rgp_end, "right",
         ifelse(t$t_start >= r$rgp_start & t$t_end <= r$rgp_end, "inside",
         ifelse(t$t_start < r$rgp_start, "overlaps_left_end", "overlaps_right_end"))))
  dist <- ifelse(rel == "left", r$rgp_start - t$t_end, ifelse(rel == "right", t$t_start - r$rgp_end, 0))
  d <- data.frame(r, trna = t$trna, strand = t$strand, t_start = t$t_start, t_end = t$t_end,
                  relation = rel, distance_bp = dist, stringsAsFactors = FALSE)
  d$border_family_on_that_side <- ifelse(d$relation %in% c("left", "overlaps_left_end"), d$left_family,
                                  ifelse(d$relation %in% c("right", "overlaps_right_end"), d$right_family, NA))
  d$copies_of_this_trna_in_genome <- as.integer(table(tr_by[[r$genome]]$trna)[d$trna])
  near[[length(near) + 1]] <- d[which.min(d$distance_bp), ]
  keep <- d[d$distance_bp <= window_bp, ]
  if (nrow(keep)) rows[[length(rows) + 1]] <- keep
}
det <- bind_rows(rows); nearest <- bind_rows(near)
write.csv(det, file.path(data_dir, "bp_spot_trna_detail.csv"), row.names = FALSE)
write.csv(nearest, file.path(data_dir, "bp_spot_trna_nearest.csv"), row.names = FALSE)

for (s in spots_trna) {
  cat("\n=====", s, "=====\n")
  n_rgp <- sum(rgp$Spot == s)
  ds <- det %>% filter(Spot == s, relation %in% c("left", "right"))
  main <- names(sort(table(ds$trna), decreasing = TRUE))[1]
  mm <- ds %>% filter(trna == main)
  cat("Main tRNA next to the RGPs:", main, "- found beside", n_distinct(paste(mm$genome, mm$RGP)), "of", n_rgp, "RGPs\n")
  cat("Copies of", main, "per genome (median, range):", median(mm$copies_of_this_trna_in_genome), ",",
      paste(range(mm$copies_of_this_trna_in_genome), collapse = " to "),
      "  -> so the same type is not automatically the same gene\n")
  cat("Distance from the RGP end to the tRNA (bp): ", paste(names(quantile(mm$distance_bp, c(0, .5, 1))), quantile(mm$distance_bp, c(0, .5, 1)), collapse = "; "), "\n")
  cat("Side of the RGP on the contig:\n"); print(table(mm$relation))
  cat("Border gene family on that same side (is the tRNA always next to the same border gene?):\n")
  print(head(sort(table(mm$border_family_on_that_side), decreasing = TRUE), 6))
  cat("Strand of the tRNA on the contig:\n"); print(table(mm$strand))
  other <- det %>% filter(Spot == s, trna != main | relation %in% c("inside", "overlaps_left_end", "overlaps_right_end"))
  cat("Other tRNAs inside, overlapping or within", window_bp, "bp (tRNA name by relation; RGP counts):\n")
  if (nrow(other) == 0) cat("  none\n") else print(sort(table(paste(other$trna, other$relation)), decreasing = TRUE)[1:min(10, length(unique(paste(other$trna, other$relation))))])
}
for (s in spots_none) {
  cat("\n=====", s, "=====\n")
  nn <- nearest %>% filter(Spot == s)
  cat("Distance to the nearest tRNA gene of any kind (bp), over", nrow(nn), "RGPs:\n")
  print(quantile(nn$distance_bp, c(0, .1, .5, .9, 1)))
  cat("Most common nearest tRNA:\n"); print(head(sort(table(nn$trna), decreasing = TRUE), 5))
}
cat("\nDone. Tables written in", data_dir, "\n")
