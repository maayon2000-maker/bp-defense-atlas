# fig_step11_rgp_baseline.R
# Fair baseline for "defense genes sit in RGPs":
#   what % of defense genes are inside an RGP, compared with the % of all OTHER genes
#   in the same pangenome partition (persistent / shell / cloud)?
# Input : pangenome_153/table/<genome>.tsv   (one PPanGGOLiN gene table per genome)
#         bp_defense_genes_pangenome.tsv     (made by map_defense_to_pangenome.py)
# Output: Figures/fig_step11_rgp_baseline.png
#         bp_rgp_baseline.csv                (the numbers behind the figure)
# Note  : descriptive only. Genes of one family in related genomes are not independent,
#         and RGPs are partly defined from accessory genes, so no p-values are given.

# 1. Install any missing packages (only the first time)
for (p in c("readr", "dplyr", "ggplot2")) {
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
}
library(readr); library(dplyr); library(ggplot2)

data_dir <- "S:/Self Project/bp_defense_atlas"
fig_dir  <- file.path(data_dir, "Figures")
dir.create(fig_dir, showWarnings = FALSE)

# 2. Read the gene tables of all genomes (only 4 columns are needed)
files <- list.files(file.path(data_dir, "pangenome_153", "table"),
                    pattern = "\\.tsv$", full.names = TRUE)
genes <- bind_rows(lapply(files, function(f) {
  read_tsv(f, col_select = c(gene, partition, RGP, Spot),
           col_types = cols(.default = "c"), show_col_types = FALSE) %>%
    mutate(genome = sub("\\.tsv$", "", basename(f)))
}))
cat("Genome tables read:", length(files), "  genes:", nrow(genes), "\n")

# 3. Mark the defense genes (same exact matches as steps 6 and 9)
def <- read_tsv(file.path(data_dir, "bp_defense_genes_pangenome.tsv"),
                show_col_types = FALSE) %>%
  filter(match_method == "exact_3prime") %>%
  distinct(pp_gene)
cat("Defense genes in the table:", sum(def$pp_gene %in% genes$gene),
    "of", nrow(def), "\n")

genes <- genes %>%
  mutate(in_rgp    = !is.na(RGP),
         group     = ifelse(gene %in% def$pp_gene, "Defense genes", "All other genes"),
         partition = factor(partition, levels = c("persistent", "shell", "cloud")))

# 4. % of genes inside an RGP: by partition, and for accessory (shell + cloud) together
by_part <- genes %>% group_by(group, partition) %>%
  summarise(n = n(), in_rgp = sum(in_rgp), .groups = "drop")
accessory <- genes %>% filter(partition %in% c("shell", "cloud")) %>%
  group_by(group) %>%
  summarise(n = n(), in_rgp = sum(in_rgp), .groups = "drop") %>%
  mutate(partition = "accessory")
all_genes <- genes %>% group_by(group) %>%
  summarise(n = n(), in_rgp = sum(in_rgp), .groups = "drop") %>%
  mutate(partition = "all")
tab <- bind_rows(mutate(by_part, partition = as.character(partition)),
                 accessory, all_genes) %>%
  mutate(pct_in_rgp = round(100 * in_rgp / n, 1)) %>%
  arrange(factor(partition, levels = c("persistent", "shell", "cloud", "accessory", "all")),
          group)
print(as.data.frame(tab))
write.csv(tab, file.path(data_dir, "bp_rgp_baseline.csv"), row.names = FALSE)

# 5. Figure: % in an RGP, defense genes vs all other genes, in the same partition
pd <- filter(tab, partition %in% c("persistent", "shell", "cloud")) %>%
  mutate(partition = factor(partition, levels = c("persistent", "shell", "cloud")),
         lab = paste0("n=", format(n, big.mark = ",", trim = TRUE)))
p <- ggplot(pd, aes(partition, pct_in_rgp, fill = group)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.7) +
  geom_text(aes(label = lab), position = position_dodge(width = 0.8),
            vjust = -0.4, size = 2.3) +
  scale_fill_manual(values = c("Defense genes" = "#D55E00", "All other genes" = "grey65"),
                    name = NULL) +
  scale_y_continuous(limits = c(0, 110), breaks = seq(0, 100, 25)) +
  labs(x = "Pangenome partition", y = "% of genes inside an RGP") +
  theme_classic(base_size = 8) +
  theme(legend.position = "bottom")
ggsave(file.path(fig_dir, "fig_step11_rgp_baseline.png"), p,
       width = 4.2, height = 3.4, dpi = 400)
cat("Saved figure to Figures.\n")
