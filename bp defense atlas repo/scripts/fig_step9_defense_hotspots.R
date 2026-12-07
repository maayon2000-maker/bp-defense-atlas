# fig_step9_defense_hotspots.R
# Which hotspots ("spots") carry defense systems, and which systems?
#   a: for each spot with >= 5 RGPs that holds defense: how many RGPs it has,
#      and what share of them carry at least one defense system
#   b: defense system types in the 8 spots with the most defense-carrying RGPs
# Input : pangenome_153/summarize_spots.tsv   (PPanGGOLiN)
#         bp_defense_genes_pangenome.tsv      (made by map_defense_to_pangenome.py)
# Output: Figures/fig_step9_defense_hotspots.png
# Note  : descriptive only. The same island is inherited by related genomes, so the
#         RGPs in one spot are not independent; no p-values are given.

# 1. Install any missing packages (only the first time)
for (p in c("readr", "dplyr", "tidyr", "ggplot2", "patchwork", "ggrepel")) {
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
}
library(readr); library(dplyr); library(tidyr)
library(ggplot2); library(patchwork); library(ggrepel)

data_dir <- "S:/Self Project/bp_defense_atlas"
fig_dir  <- file.path(data_dir, "Figures")
dir.create(fig_dir, showWarnings = FALSE)

# 2. Read the spot table and the defense genes (one row per defense gene)
spots <- read_tsv(file.path(data_dir, "pangenome_153", "summarize_spots.tsv"),
                  show_col_types = FALSE)
g <- read_tsv(file.path(data_dir, "bp_defense_genes_pangenome.tsv"),
              show_col_types = FALSE) %>%
  filter(match_method == "exact_3prime") %>%
  distinct(pp_gene, .keep_all = TRUE)
in_spot <- g %>% filter(!is.na(Spot))

# 3. Per spot: RGPs that carry defense, and the share of all RGPs in that spot
per_spot <- in_spot %>%
  group_by(spot = Spot) %>%
  summarise(rgp_def = n_distinct(RGP),
            systems = n_distinct(paste(genome, sys_id)), .groups = "drop") %>%
  left_join(select(spots, spot, nb_rgp, mean_nb_genes), by = "spot") %>%
  mutate(pct = 100 * rgp_def / nb_rgp) %>%
  arrange(desc(rgp_def))
cat("Spots holding defense:", nrow(per_spot), "of", nrow(spots), "\n")
cat("RGPs in spots carrying defense:", sum(per_spot$rgp_def), "of", sum(spots$nb_rgp), "\n")

# 4. Panel a
pa_dat <- filter(per_spot, nb_rgp >= 5)
lab    <- filter(pa_dat, rgp_def >= 25)
pa <- ggplot(pa_dat, aes(nb_rgp, pct, size = mean_nb_genes)) +
  geom_point(colour = "#10345E", alpha = 0.7) +
  geom_text_repel(data = lab, aes(label = spot), size = 2.5, colour = "grey20",
                  min.segment.length = 0, show.legend = FALSE) +
  scale_size_continuous(range = c(1, 5), name = "Mean genes\nper RGP") +
  labs(x = "RGPs in the spot",
       y = "% of the spot's RGPs carrying defense") +
  theme_classic(base_size = 8)

# 5. Panel b: system types in the 8 spots with the most defense-carrying RGPs
top_spots <- per_spot$spot[1:8]
sysd <- in_spot %>%
  distinct(genome, sys_id, type, spot = Spot) %>%
  filter(spot %in% top_spots)
top_types <- sysd %>% count(type, sort = TRUE) %>% slice_head(n = 8) %>% pull(type)
sysd <- sysd %>%
  mutate(type = ifelse(type %in% top_types, type, "other"),
         type = factor(type, levels = c(top_types, "other")),
         spot = factor(spot, levels = rev(top_spots))) %>%
  count(spot, type)
pal <- c("#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2",
         "#D55E00", "#CC79A7", "#999999", "grey85")
pb <- ggplot(sysd, aes(n, spot, fill = type)) +
  geom_col(width = 0.75, colour = "white", linewidth = 0.2) +
  scale_fill_manual(values = pal, name = NULL) +
  guides(fill = guide_legend(nrow = 3)) +
  labs(x = "Defense systems found in the spot (all genomes)", y = NULL) +
  theme_classic(base_size = 8) +
  theme(legend.position = "bottom", legend.key.size = unit(3, "mm"))

fig <- pa + pb + plot_layout(widths = c(1, 1)) +
  plot_annotation(tag_levels = "a")
ggsave(file.path(fig_dir, "fig_step9_defense_hotspots.png"), fig,
       width = 7.2, height = 3.8, dpi = 400)
cat("Saved figure to Figures.\n")
