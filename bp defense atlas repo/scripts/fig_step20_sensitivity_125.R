# fig_step20_sensitivity_125.R
# Sensitivity check: do the defense-gene results of steps 6, 9 and 11 change when the
# pangenome is built from 125 genomes (clustered at 99.9% ANI) instead of 153 genomes
# (99.99% ANI)?  Both pangenomes were built with the same PPanGGOLiN settings.
#   a: partition of defense genes vs all genes (step 6)
#   b: % of genes inside a region of genomic plasticity (RGP), defense vs other (step 11)
#   c: share of each defense-system type among all systems (153 vs 125)
# Input : pangenome_153/table/*.tsv, pangenome_153/summarize_spots.tsv
#         pangenome_125/table/*.tsv, pangenome_125/summarize_spots.tsv
#         bp_defense_genes_pangenome.tsv       (153 genomes, map_defense_to_pangenome.py)
#         bp_defense_genes_pangenome_125.tsv   (125 genomes, map_defense_to_pangenome.py)
# Output: Figures/fig_step20_sensitivity_125.png
#         bp_sensitivity_summary.csv, bp_sensitivity_types.csv
# Note  : descriptive only, no p-values. Spot and RGP numbers (spot_4 ...) are given by
#         each PPanGGOLiN run separately, so spot names cannot be compared between the two
#         runs; only counts and shares are compared.

# 1. Packages
for (p in c("readr", "dplyr", "tidyr", "ggplot2", "patchwork", "ggrepel")) {
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
}
library(readr); library(dplyr); library(tidyr); library(ggplot2)
library(patchwork); library(ggrepel)

data_dir <- "S:/Self Project/bp_defense_atlas"
fig_dir  <- file.path(data_dir, "Figures")
dir.create(fig_dir, showWarnings = FALSE)
lev <- c("persistent", "shell", "cloud")

sets <- list(
  "153 genomes" = c(dir = "pangenome_153", genes = "bp_defense_genes_pangenome.tsv"),
  "125 genomes" = c(dir = "pangenome_125", genes = "bp_defense_genes_pangenome_125.tsv"))

# 2. Read one pangenome (gene tables, defense genes, spot table)
read_set <- function(dir, genes_file) {
  files <- list.files(file.path(data_dir, dir, "table"), pattern = "\\.tsv$", full.names = TRUE)
  tabs <- bind_rows(lapply(files, function(f) {
    read_tsv(f, col_select = c(gene, partition, RGP, Spot),
             col_types = cols(.default = "c"), show_col_types = FALSE) %>%
      mutate(genome = sub("\\.tsv$", "", basename(f)))
  }))
  raw <- read_tsv(file.path(data_dir, genes_file), col_types = cols(.default = "c"),
                  show_col_types = FALSE) %>% distinct()
  list(tabs = tabs, raw = raw,
       g = raw %>% filter(match_method == "exact_3prime") %>% distinct(pp_gene, .keep_all = TRUE),
       spots = read_tsv(file.path(data_dir, dir, "summarize_spots.tsv"), show_col_types = FALSE))
}

# 3. Numbers for one pangenome
get_numbers <- function(s) {
  genomes <- unique(s$tabs$genome)
  sys_g   <- s$raw %>% distinct(genome, sys_id, type)
  per_gen <- sys_g %>% count(genome)
  n_sys   <- per_gen$n[match(genomes, per_gen$genome)]; n_sys[is.na(n_sys)] <- 0
  tabs <- s$tabs %>%
    mutate(is_def = gene %in% s$g$pp_gene, in_rgp = !is.na(RGP),
           partition = factor(partition, levels = lev))
  share <- function(d, grp) d %>% count(partition) %>%
    mutate(pct = 100 * n / sum(n), group = grp)
  part <- bind_rows(share(tabs, "All genes"), share(filter(tabs, is_def), "Defense genes"))
  rgp <- tabs %>% mutate(group = ifelse(is_def, "Defense genes", "Other genes")) %>%
    group_by(group, partition) %>%
    summarise(n = n(), in_rgp = sum(in_rgp), .groups = "drop") %>%
    mutate(pct_in_rgp = 100 * in_rgp / n)
  rgp_all <- tabs %>% mutate(group = ifelse(is_def, "Defense genes", "Other genes")) %>%
    group_by(group) %>% summarise(pct = 100 * mean(in_rgp), .groups = "drop")
  in_spot <- s$g %>% filter(!is.na(Spot))
  def_rgps <- in_spot %>% group_by(Spot) %>% summarise(r = n_distinct(RGP), .groups = "drop")
  types <- sys_g %>% count(type, name = "systems") %>% mutate(share = 100 * systems / sum(systems))
  summ <- c(
    genomes = length(genomes),
    defense_systems = nrow(sys_g),
    defense_genes_matched = nrow(s$g),
    defense_genes_unmatched = sum(s$raw$match_method != "exact_3prime"),
    systems_per_genome_median = median(n_sys),
    systems_per_genome_q1 = unname(quantile(n_sys, 0.25)),
    systems_per_genome_q3 = unname(quantile(n_sys, 0.75)),
    pct_defense_genes_persistent = part$pct[part$group == "Defense genes" & part$partition == "persistent"],
    pct_defense_genes_shell      = part$pct[part$group == "Defense genes" & part$partition == "shell"],
    pct_defense_genes_cloud      = part$pct[part$group == "Defense genes" & part$partition == "cloud"],
    pct_all_genes_persistent = part$pct[part$group == "All genes" & part$partition == "persistent"],
    pct_all_genes_shell      = part$pct[part$group == "All genes" & part$partition == "shell"],
    pct_all_genes_cloud      = part$pct[part$group == "All genes" & part$partition == "cloud"],
    pct_defense_genes_in_rgp = rgp_all$pct[rgp_all$group == "Defense genes"],
    pct_other_genes_in_rgp   = rgp_all$pct[rgp_all$group == "Other genes"],
    spots_total = nrow(s$spots),
    spots_with_defense = nrow(def_rgps),
    rgps_carrying_defense_in_spots = sum(def_rgps$r),
    pct_defense_genes_in_a_spot = 100 * nrow(in_spot) / nrow(s$g))
  list(summ = summ, part = part, rgp = rgp, types = types)
}

res <- lapply(names(sets), function(nm) get_numbers(read_set(sets[[nm]]["dir"], sets[[nm]]["genes"])))
names(res) <- names(sets)

# 4. Print and save the comparison
summary_tab <- data.frame(metric = names(res[[1]]$summ),
                          g153 = round(unname(res[[1]]$summ), 2),
                          g125 = round(unname(res[[2]]$summ), 2))
names(summary_tab)[2:3] <- names(sets)
cat("\nComparison of the two pangenomes:\n")
print(summary_tab, row.names = FALSE)
write.csv(summary_tab, file.path(data_dir, "bp_sensitivity_summary.csv"), row.names = FALSE)

types <- full_join(res[[1]]$types, res[[2]]$types, by = "type", suffix = c("_153", "_125")) %>%
  mutate(across(where(is.numeric), ~ replace_na(.x, 0))) %>%
  arrange(desc(systems_153))
cat("\nDefense-system types (number of systems and % of all systems), top 15 of the 153 set:\n")
print(as.data.frame(mutate(slice_head(types, n = 15), across(where(is.numeric), ~ round(.x, 1)))),
      row.names = FALSE)
cat("\nSpearman correlation of the type shares (153 vs 125; descriptive):",
    round(cor(types$share_153, types$share_125, method = "spearman"), 3), "\n")
write.csv(types, file.path(data_dir, "bp_sensitivity_types.csv"), row.names = FALSE)

# 5. Figure
cols <- c(persistent = "#10345E", shell = "#7FAED3", cloud = "#D98C3F")
pa_d <- bind_rows(lapply(names(res), function(nm) mutate(res[[nm]]$part, set = nm))) %>%
  mutate(row = factor(paste0(group, ", ", sub(" genomes", "", set)),
                      levels = rev(c("Defense genes, 153", "All genes, 153",
                                     "Defense genes, 125", "All genes, 125"))),
         partition = factor(partition, levels = rev(lev)))
pa <- ggplot(pa_d, aes(pct, row, fill = partition)) +
  geom_col(width = 0.65) +
  scale_fill_manual(values = cols, breaks = lev, name = "Partition") +
  scale_x_continuous(expand = c(0, 0)) + coord_cartesian(xlim = c(0, 100)) +
  labs(x = "Share of genes (%)", y = NULL, title = "Partition")
pb_d <- bind_rows(lapply(names(res), function(nm) mutate(res[[nm]]$rgp, set = nm))) %>%
  mutate(set = factor(set, levels = names(sets)))
pb <- ggplot(pb_d, aes(partition, pct_in_rgp, fill = group)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.7) +
  facet_wrap(~ set) +
  scale_fill_manual(values = c("Defense genes" = "#D55E00", "Other genes" = "grey65"), name = NULL) +
  coord_cartesian(ylim = c(0, 100)) +
  scale_x_discrete(labels = c(persistent = "pers.", shell = "shell", cloud = "cloud")) +
  labs(x = NULL, y = "% of genes inside an RGP", title = "Regions of genomic plasticity")
lab <- filter(types, pmax(share_153, share_125) >= 3)
pc <- ggplot(types, aes(share_153, share_125)) +
  geom_abline(slope = 1, intercept = 0, colour = "grey70", linewidth = 0.3) +
  geom_point(size = 1.2, colour = "#4C72B0", alpha = 0.8) +
  geom_text_repel(data = lab, aes(label = gsub("_", " ", type)), size = 2.2,
                  min.segment.length = 0, colour = "grey20") +
  labs(x = "% of systems, 153 genomes", y = "% of systems, 125 genomes",
       title = "System types")
base <- theme_classic(base_size = 8) +
  theme(plot.title = element_text(size = 8), legend.key.size = unit(3, "mm"),
        legend.text = element_text(size = 6), legend.position = "bottom")
fig <- (pa + pb + pc + plot_layout(widths = c(1.1, 1.3, 1))) +
  plot_annotation(tag_levels = "a",
    caption = "Grey line in c: equal share in both pangenomes.") & base
ggsave(file.path(fig_dir, "fig_step20_sensitivity_125.png"), fig,
       width = 7.4, height = 3.4, dpi = 400)
cat("\nSaved figure to Figures.\n")
