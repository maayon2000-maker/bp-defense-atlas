# fig_step24_padloc_pangenome.R
# Do the PADLOC genes sit in the same parts of the pangenome as the DefenseFinder genes?
#   a: share of persistent / shell / cloud genes in each group of defense genes
#   b: % of genes inside an RGP (region of genomic plasticity) in each group
#      (dashed line = % for ALL genes of the 153 genomes, the baseline)
# Input : bp_padloc_pangenome_summary.csv   (made by map_padloc_to_pangenome.py)
#         pangenome_153/table/<genome>.tsv  (one PPanGGOLiN gene table per genome; for the baseline)
# Output: Figures/fig_step24_padloc_pangenome.png
#         bp_padloc_figure_table.csv        (the numbers behind the figure)
# Note  : descriptive only. Genes in related genomes are not independent and RGPs are partly
#         defined from accessory genes, so no p-values are given. PDC and HEC are PADLOC's own
#         candidate systems, and DMS_other and "other" are its loose models.

# 1. Install any missing packages (only the first time)
for (p in c("readr", "dplyr", "ggplot2", "patchwork")) {
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
}
library(readr); library(dplyr); library(ggplot2); library(patchwork)

data_dir <- "S:/Self Project/bp_defense_atlas"
fig_dir  <- file.path(data_dir, "Figures")
dir.create(fig_dir, showWarnings = FALSE)

# 2. Read the summary table and keep the groups to draw (in this order, top to bottom)
sm <- read_csv(file.path(data_dir, "bp_padloc_pangenome_summary.csv"), show_col_types = FALSE)
lk <- data.frame(
  key = c("DefenseFinder all genes",
          "DefenseFinder genes: also_PADLOC",
          "DefenseFinder genes: DefenseFinder_only",
          "PADLOC all genes",
          "PADLOC named systems: also_DefenseFinder",
          "PADLOC named systems: PADLOC_only",
          "PADLOC: PDC candidate",
          "PADLOC: HEC candidate",
          "PADLOC: dXTPase",
          "PADLOC: DMS_other",
          "PADLOC: other (loose) model"),
  label = c("DefenseFinder: all genes",
            "DefenseFinder: also found by PADLOC",
            "DefenseFinder: not found by PADLOC",
            "PADLOC: all genes",
            "PADLOC named: also found by DefenseFinder",
            "PADLOC named: not found by DefenseFinder",
            "PADLOC: PDC candidates",
            "PADLOC: HEC candidates",
            "PADLOC: dXTPase",
            "PADLOC: DMS_other",
            "PADLOC: other (loose) models"),
  stringsAsFactors = FALSE)
miss <- setdiff(lk$key, sm$group)
if (length(miss) > 0) stop("Group(s) missing in the summary file: ", paste(miss, collapse = "; "))
d <- sm[match(lk$key, sm$group), ]
d$label <- lk$label
d <- as.data.frame(d[, c("label", "n_with_pangenome_gene", "pct_persistent", "pct_shell",
                         "pct_cloud", "pct_in_RGP")])

# 3. Baseline: ALL genes of the 153 genomes (same reading as step 11: empty RGP = not in an RGP)
files <- list.files(file.path(data_dir, "pangenome_153", "table"),
                    pattern = "\\.tsv$", full.names = TRUE)
allg <- bind_rows(lapply(files, function(f) {
  read_tsv(f, col_select = c(partition, RGP),
           col_types = cols(.default = "c"), show_col_types = FALSE)
}))
cat("Genome tables read:", length(files), "  genes:", nrow(allg), "\n")
b <- data.frame(label = "All genes of the 153 genomes",
                n_with_pangenome_gene = nrow(allg),
                pct_persistent = 100 * mean(allg$partition == "persistent"),
                pct_shell      = 100 * mean(allg$partition == "shell"),
                pct_cloud      = 100 * mean(allg$partition == "cloud"),
                pct_in_RGP     = 100 * mean(!is.na(allg$RGP)))
d <- rbind(b, d)
d$lab <- paste0(d$label, "  (n=", format(d$n_with_pangenome_gene, big.mark = ",", trim = TRUE), ")")
d$lab <- factor(d$lab, levels = rev(d$lab))      # first row at the top
write.csv(transform(d, lab = as.character(lab)),
          file.path(data_dir, "bp_padloc_figure_table.csv"), row.names = FALSE)
print(d[, c("label", "n_with_pangenome_gene", "pct_persistent", "pct_shell", "pct_cloud", "pct_in_RGP")],
      digits = 3)

# 4. Panel a: persistent / shell / cloud
la <- rbind(data.frame(lab = d$lab, partition = "persistent", pct = d$pct_persistent),
            data.frame(lab = d$lab, partition = "shell",      pct = d$pct_shell),
            data.frame(lab = d$lab, partition = "cloud",      pct = d$pct_cloud))
la$partition <- factor(la$partition, levels = c("cloud", "shell", "persistent"))
cols <- c(persistent = "#10345E", shell = "#7FAED3", cloud = "#D98C3F")

base_theme <- theme_classic(base_size = 8) +
  theme(axis.text  = element_text(size = 7, colour = "black"),
        axis.title = element_text(size = 8),
        legend.text = element_text(size = 7), legend.title = element_text(size = 8),
        plot.tag = element_text(face = "bold", size = 9))

pa <- ggplot(la, aes(x = pct, y = lab, fill = partition)) +
  geom_col(width = 0.7, colour = "white", linewidth = 0.2) +
  scale_fill_manual(values = cols, breaks = c("persistent", "shell", "cloud"),
                    name = "Partition") +
  scale_x_continuous(breaks = seq(0, 100, 25), expand = c(0, 0)) +
  coord_cartesian(xlim = c(0, 100)) +
  labs(x = "% of genes in each pangenome partition", y = NULL) +
  base_theme + theme(legend.position = "bottom")

# 5. Panel b: % of genes inside an RGP
pb <- ggplot(d, aes(x = pct_in_RGP, y = lab)) +
  geom_col(fill = "#D55E00", width = 0.7) +
  geom_vline(xintercept = b$pct_in_RGP, linetype = "dashed", colour = "grey30", linewidth = 0.4) +
  geom_text(aes(label = sprintf("%.0f", pct_in_RGP)), hjust = -0.25, size = 2.5) +
  scale_x_continuous(limits = c(0, 120), breaks = seq(0, 100, 25), expand = c(0, 0)) +
  labs(x = "% of genes in an RGP\n(dashed line = all genes)", y = NULL) +
  base_theme +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(),
        axis.line.y = element_blank())

p <- (pa | pb) + plot_layout(widths = c(1.3, 1)) + plot_annotation(tag_levels = "a")
ggsave(file.path(fig_dir, "fig_step24_padloc_pangenome.png"), p,
       width = 7.2, height = 3.9, dpi = 400)
cat("Saved figure to Figures.\n")
