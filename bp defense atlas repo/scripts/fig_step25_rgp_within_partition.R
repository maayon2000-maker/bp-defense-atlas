# fig_step25_rgp_within_partition.R
# Fair check of "defense genes sit in RGPs" for BOTH finders:
#   Genes in RGPs (regions of genomic plasticity) are mostly accessory (shell + cloud), and most
#   defense genes are accessory too. So defense genes are compared with OTHER genes of the SAME
#   partition, not with all genes.
#   Left panel : % of accessory (shell + cloud) genes inside an RGP, per group of defense genes
#   Right panel: the same for persistent genes (few groups have any)
#   Grey bar and dashed line = all genes that are NOT in any DefenseFinder or PADLOC system.
# Input : pangenome_153/table/<genome>.tsv        (PPanGGOLiN gene tables)
#         bp_defense_genes_pangenome.tsv          (DefenseFinder genes, step 6)
#         bp_padloc_genes_pangenome.tsv           (PADLOC genes, step 23)
# Output: Figures/fig_step25_rgp_within_partition.png
#         bp_rgp_within_partition.csv             (numbers for persistent, shell, cloud and accessory)
# Note  : descriptive only. Genes of related genomes are not independent and RGPs are partly
#         defined from accessory genes, so no p-values are given. Pale bars have fewer than
#         20 genes. A gene counts once per group even if it is in two systems.

# 1. Install any missing packages (only the first time)
for (p in c("readr", "dplyr", "ggplot2")) {
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
}
library(readr); library(dplyr); library(ggplot2)

data_dir <- "S:/Self Project/bp_defense_atlas"
fig_dir  <- file.path(data_dir, "Figures")
dir.create(fig_dir, showWarnings = FALSE)

# 2. All genes of the 153 genomes (an empty RGP cell = not in an RGP, as in step 11)
files <- list.files(file.path(data_dir, "pangenome_153", "table"),
                    pattern = "\\.tsv$", full.names = TRUE)
genes <- bind_rows(lapply(files, function(f) {
  read_tsv(f, col_select = c(gene, partition, RGP),
           col_types = cols(.default = "c"), show_col_types = FALSE)
}))
genes <- genes %>% mutate(in_rgp = !is.na(RGP))
cat("Genome tables read:", length(files), "  genes:", nrow(genes), "\n")

# 3. Defense genes of each finder (pangenome gene names; only genes that found a pangenome gene)
df <- read_tsv(file.path(data_dir, "bp_defense_genes_pangenome.tsv"),
               col_types = cols(.default = "c"), show_col_types = FALSE) %>%
  filter(!is.na(pp_gene))
pl <- read_tsv(file.path(data_dir, "bp_padloc_genes_pangenome.tsv"),
               col_types = cols(.default = "c"), show_col_types = FALSE) %>%
  filter(!is.na(pp_gene))
df_g <- unique(df$pp_gene)
pl_g <- unique(pl$pp_gene)
pick <- function(grp) unique(pl$pp_gene[pl$group == grp])

sets <- list(
  "DefenseFinder: all genes"                  = df_g,
  "DefenseFinder: also found by PADLOC"       = intersect(df_g, pl_g),
  "DefenseFinder: not found by PADLOC"        = setdiff(df_g, pl_g),
  "PADLOC: all genes"                         = pl_g,
  "PADLOC named: also found by DefenseFinder" = unique(pl$pp_gene[pl$group == "named system" &
                                                                   pl$df_status == "also_DefenseFinder"]),
  "PADLOC named: not found by DefenseFinder"  = unique(pl$pp_gene[pl$group == "named system" &
                                                                   pl$df_status == "PADLOC_only"]),
  "PADLOC: PDC candidates"                    = pick("PDC candidate"),
  "PADLOC: HEC candidates"                    = pick("HEC candidate"),
  "PADLOC: dXTPase"                           = pick("dXTPase"),
  "PADLOC: DMS_other"                         = pick("DMS_other"),
  "PADLOC: other (loose) models"              = pick("other (loose) model")
)
base_label <- "Other genes (no defense system)"
sets <- c(setNames(list(setdiff(genes$gene, union(df_g, pl_g))), base_label), sets)

# 4. % of genes inside an RGP, per group and partition
summarise_group <- function(g, label) {
  d <- genes[genes$gene %in% g, ]
  bind_rows(lapply(c("persistent", "shell", "cloud", "accessory"), function(p) {
    x <- if (p == "accessory") d[d$partition %in% c("shell", "cloud"), ] else d[d$partition == p, ]
    data.frame(group = label, partition = p, n = nrow(x), in_rgp = sum(x$in_rgp),
               pct_in_rgp = ifelse(nrow(x) > 0, round(100 * sum(x$in_rgp) / nrow(x), 1), NA),
               stringsAsFactors = FALSE)
  }))
}
tab <- bind_rows(lapply(names(sets), function(nm) summarise_group(sets[[nm]], nm)))
tab$group <- factor(tab$group, levels = names(sets))
tab <- tab %>% arrange(group, factor(partition, levels = c("accessory", "persistent", "shell", "cloud")))
print(as.data.frame(tab), row.names = FALSE)
write.csv(tab, file.path(data_dir, "bp_rgp_within_partition.csv"), row.names = FALSE)

# 5. Figure
pd <- tab %>% filter(partition %in% c("accessory", "persistent")) %>%
  mutate(panel = factor(ifelse(partition == "accessory", "Accessory genes (shell + cloud)",
                               "Persistent genes"),
                        levels = c("Accessory genes (shell + cloud)", "Persistent genes")),
         group = factor(as.character(group), levels = rev(names(sets))),
         pct0  = ifelse(is.na(pct_in_rgp), 0, pct_in_rgp),
         kind  = ifelse(as.character(group) == base_label, "base", "defense"),
         a     = ifelse(n < 20, 0.35, 1),
         lab   = paste0("n=", format(n, big.mark = ",", trim = TRUE)))
base_line <- pd %>% filter(kind == "base") %>% select(panel, base = pct0)

p <- ggplot(pd, aes(x = pct0, y = group)) +
  geom_col(aes(fill = kind, alpha = a), width = 0.7) +
  geom_vline(data = base_line, aes(xintercept = base), linetype = "dashed",
             colour = "grey30", linewidth = 0.4) +
  geom_text(aes(label = lab), hjust = -0.1, size = 2.5) +
  facet_wrap(~panel, nrow = 1) +
  scale_fill_manual(values = c(base = "grey65", defense = "#D55E00"), guide = "none") +
  scale_alpha_identity() +
  scale_x_continuous(limits = c(0, 140), breaks = seq(0, 100, 25), expand = c(0, 0)) +
  labs(x = "% of genes inside an RGP (dashed line = other genes, no defense system)", y = NULL) +
  theme_classic(base_size = 8) +
  theme(axis.text = element_text(size = 7, colour = "black"),
        axis.title = element_text(size = 8),
        strip.text = element_text(size = 8, face = "bold"),
        strip.background = element_blank())
ggsave(file.path(fig_dir, "fig_step25_rgp_within_partition.png"), p,
       width = 7.2, height = 3.9, dpi = 400)
cat("Saved figure to Figures.\n")
