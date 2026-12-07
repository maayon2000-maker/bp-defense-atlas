# fig_step12_prophage_overlap.R
# Do defense genes sit inside predicted prophages (geNomad), and does that explain
# their high share inside RGPs?
#   a: % of genes inside a predicted prophage, defense genes vs all other genes,
#      by pangenome partition (persistent / shell / cloud)
#   b: for accessory genes (shell + cloud): inside a prophage / in an RGP but outside
#      any prophage / outside RGPs
# Input : pangenome_153/table/<genome>.tsv         (PPanGGOLiN gene tables)
#         bp_defense_genes_pangenome.tsv           (made by map_defense_to_pangenome.py)
#         genomad/out/<genome>/*_summary/*_virus_summary.tsv   (geNomad, 153 runs)
# Output: Figures/fig_step12_prophage_overlap.png
#         bp_prophage_overlap.csv, bp_defense_in_prophage_by_type.csv
# Note  : descriptive only. "In a prophage" = the gene overlaps a geNomad provirus
#         region by at least 1 bp. These are computational predictions. Genes of one
#         family in related genomes are not independent, so no p-values are given.

# 1. Install any missing packages (only the first time)
for (p in c("readr", "dplyr", "ggplot2", "patchwork")) {
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
}
library(readr); library(dplyr); library(ggplot2); library(patchwork)

data_dir <- "S:/Self Project/bp_defense_atlas"
fig_dir  <- file.path(data_dir, "Figures")
dir.create(fig_dir, showWarnings = FALSE)

# 2. Gene tables of all genomes (position, partition, RGP)
tabs <- list.files(file.path(data_dir, "pangenome_153", "table"),
                   pattern = "\\.tsv$", full.names = TRUE)
genes <- bind_rows(lapply(tabs, function(f) {
  read_tsv(f, col_select = c(gene, contig, start, stop, partition, RGP),
           col_types = cols(.default = "c"), show_col_types = FALSE) %>%
    mutate(genome = sub("\\.tsv$", "", basename(f)))
}))
genes <- genes %>%
  mutate(g_start = pmin(as.numeric(start), as.numeric(stop)),
         g_end   = pmax(as.numeric(start), as.numeric(stop)),
         partition = factor(partition, levels = c("persistent", "shell", "cloud")))
cat("Genome tables:", length(tabs), "  genes:", nrow(genes), "\n")

# 3. geNomad results: one virus_summary table per genome
vs <- list.files(file.path(data_dir, "genomad", "out"),
                 pattern = "_virus_summary\\.tsv$", recursive = TRUE, full.names = TRUE)
cat("Genomes with a geNomad result:", length(vs), "of", length(tabs), "\n")
pv <- bind_rows(lapply(vs, function(f) {
  x <- read_tsv(f, col_types = cols(.default = "c"), show_col_types = FALSE)
  if (nrow(x) == 0) return(NULL)
  x$genome <- basename(dirname(dirname(f)))   # .../out/<genome>/<prefix>_summary/<file>
  x
}))
prov <- pv %>% filter(topology == "Provirus") %>%
  mutate(contig = sub("\\|provirus_.*$", "", seq_name),
         p_start = as.numeric(sub("-.*$", "", coordinates)),
         p_end   = as.numeric(sub("^.*-", "", coordinates)))
cat("Predicted proviruses:", nrow(prov), "in", n_distinct(prov$genome), "genomes\n")
cat("Whole-contig virus calls (not used below):", sum(pv$topology != "Provirus"), "\n")

# 4. Mark genes that overlap a provirus region by at least 1 bp
genes$in_prophage <- FALSE
gl <- split(seq_len(nrow(genes)), genes$genome)
for (i in seq_len(nrow(prov))) {
  idx <- gl[[prov$genome[i]]]
  hit <- idx[genes$contig[idx] == prov$contig[i] &
             genes$g_start[idx] <= prov$p_end[i] & genes$g_end[idx] >= prov$p_start[i]]
  genes$in_prophage[hit] <- TRUE
}

# 5. Mark the defense genes (same exact matches as steps 6, 9 and 11)
def <- read_tsv(file.path(data_dir, "bp_defense_genes_pangenome.tsv"),
                show_col_types = FALSE) %>%
  filter(match_method == "exact_3prime") %>%
  distinct(pp_gene, .keep_all = TRUE) %>%
  select(pp_gene, type)
genes <- genes %>%
  left_join(def, by = c("gene" = "pp_gene")) %>%
  mutate(group = ifelse(!is.na(type), "Defense genes", "All other genes"),
         in_rgp = !is.na(RGP))
cat("Defense genes found:", sum(genes$group == "Defense genes"), "of", nrow(def), "\n")

# 6. Table: % of genes inside a prophage, by partition
sumfun <- function(d) d %>% group_by(group) %>%
  summarise(n = n(), in_prophage = sum(in_prophage), .groups = "drop")
tab <- bind_rows(
  genes %>% group_by(group, partition) %>%
    summarise(n = n(), in_prophage = sum(in_prophage), .groups = "drop") %>%
    mutate(partition = as.character(partition)),
  sumfun(filter(genes, partition %in% c("shell", "cloud"))) %>% mutate(partition = "accessory"),
  sumfun(genes) %>% mutate(partition = "all")) %>%
  mutate(pct_in_prophage = round(100 * in_prophage / n, 1)) %>%
  arrange(factor(partition, levels = c("persistent", "shell", "cloud", "accessory", "all")), group)
print(as.data.frame(tab))
write.csv(tab, file.path(data_dir, "bp_prophage_overlap.csv"), row.names = FALSE)

# 7. Accessory genes: prophage / RGP outside prophage / outside RGPs
acc <- genes %>% filter(partition %in% c("shell", "cloud")) %>%
  mutate(cat = case_when(in_prophage ~ "Inside a predicted prophage",
                         in_rgp ~ "In an RGP, outside any prophage",
                         TRUE ~ "Outside RGPs")) %>%
  count(group, cat) %>% group_by(group) %>%
  mutate(pct = round(100 * n / sum(n), 1)) %>% ungroup()
cat("\nAccessory genes (shell + cloud):\n"); print(as.data.frame(acc))

# 8. Which defense types sit in prophages
by_type <- genes %>% filter(group == "Defense genes") %>%
  group_by(type) %>%
  summarise(n_genes = n(), in_prophage = sum(in_prophage), .groups = "drop") %>%
  mutate(pct_in_prophage = round(100 * in_prophage / n_genes, 1)) %>%
  arrange(desc(in_prophage))
cat("\nDefense gene types by genes inside a prophage (top 12):\n")
print(as.data.frame(head(by_type, 12)))
write.csv(by_type, file.path(data_dir, "bp_defense_in_prophage_by_type.csv"), row.names = FALSE)

# 9. Figure
cols_g <- c("Defense genes" = "#D55E00", "All other genes" = "grey65")
pa_dat <- filter(tab, partition %in% c("persistent", "shell", "cloud")) %>%
  mutate(partition = factor(partition, levels = c("persistent", "shell", "cloud")),
         lab = paste0("n=", format(n, big.mark = ",", trim = TRUE)))
pa <- ggplot(pa_dat, aes(partition, pct_in_prophage, fill = group)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.7) +
  geom_text(aes(label = lab), position = position_dodge(width = 0.8),
            vjust = -0.4, size = 2.2) +
  scale_fill_manual(values = cols_g, name = NULL) +
  scale_y_continuous(limits = c(0, 110), breaks = seq(0, 100, 25)) +
  labs(x = "Pangenome partition", y = "% of genes inside a predicted prophage") +
  theme_classic(base_size = 8) + theme(legend.position = "bottom")

acc <- acc %>% mutate(
  cat = factor(cat, levels = c("Outside RGPs", "In an RGP, outside any prophage",
                               "Inside a predicted prophage")),
  group = factor(group, levels = c("All other genes", "Defense genes")))
pb <- ggplot(acc, aes(group, pct, fill = cat)) +
  geom_col(width = 0.6, colour = "white", linewidth = 0.2) +
  scale_fill_manual(values = c("Outside RGPs" = "grey85",
                               "In an RGP, outside any prophage" = "#56B4E9",
                               "Inside a predicted prophage" = "#D55E00"), name = NULL) +
  guides(fill = guide_legend(ncol = 1, reverse = TRUE)) +
  labs(x = "Accessory genes (shell + cloud)", y = "% of genes") +
  theme_classic(base_size = 8) + theme(legend.position = "bottom")

fig <- pa + pb + plot_layout(widths = c(1.3, 1)) + plot_annotation(tag_levels = "a")
ggsave(file.path(fig_dir, "fig_step12_prophage_overlap.png"), fig,
       width = 7.2, height = 3.8, dpi = 400)
cat("Saved figure to Figures.\n")
