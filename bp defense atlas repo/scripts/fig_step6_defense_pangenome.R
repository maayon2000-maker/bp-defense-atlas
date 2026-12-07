# fig_step6_defense_pangenome.R
# Where do defense genes sit in the B. pseudomallei pangenome (153 genomes)?
#   a: partition of defense genes vs all genes
#   b: partition of defense genes for the 12 most frequent system types
# Input : bp_defense_genes_pangenome.tsv (made by map_defense_to_pangenome.py)
#         pangenome_153/genomes_statistics.tsv (PPanGGOLiN)
# Output: Figures/fig_step6_defense_pangenome.png

# 1. Install any missing packages (only the first time)
for (p in c("ggplot2", "patchwork", "readr", "dplyr")) {
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
}
library(ggplot2); library(patchwork); library(readr); library(dplyr)

# 2. Project folder
data_dir <- "S:/Self Project/bp_defense_atlas"
setwd(data_dir)

# 3. Read defense genes; keep matched genes; drop identical duplicate rows
g <- read_tsv("bp_defense_genes_pangenome.tsv", show_col_types = FALSE,
              col_types = cols(.default = col_character())) %>%
  distinct() %>%
  filter(match_method == "exact_3prime")
n_def <- nrow(g)

# 4. Baseline: all genes in the 153 genomes, by partition
st <- read_tsv("pangenome_153/genomes_statistics.tsv", comment = "#", show_col_types = FALSE)
all_genes <- c(persistent = sum(st$Persistent_genes), shell = sum(st$Shell_genes),
               cloud = sum(st$Cloud_genes))
lev <- c("persistent", "shell", "cloud")
cols <- c(persistent = "#10345E", shell = "#7FAED3", cloud = "#D98C3F")

pa_data <- bind_rows(
  data.frame(set = "All genes", partition = lev, pct = 100 * all_genes[lev] / sum(all_genes)),
  data.frame(set = "Defense genes", partition = lev,
             pct = 100 * as.numeric(table(factor(g$partition, levels = lev))) / n_def)
) %>% mutate(partition = factor(partition, levels = rev(lev)),
             set = factor(set, levels = c("Defense genes", "All genes")))

pa <- ggplot(pa_data, aes(x = pct, y = set, fill = partition)) +
  geom_col(width = 0.6) +
  geom_text(aes(label = ifelse(pct >= 5, sprintf("%.0f%%", pct), "")),
            position = position_stack(vjust = 0.5), size = 2.6,
            colour = ifelse(pa_data$partition == "shell", "black", "white")) +
  scale_fill_manual(values = cols, breaks = lev, name = "Partition") +
  scale_x_continuous(expand = c(0, 0), limits = c(0, 100)) +
  labs(title = paste0("Defense genes (n = ", n_def, ") vs all genes"),
       x = "Share of genes (%)", y = NULL)

# 5. Panel b: 12 most frequent system types (counted as systems)
sysn <- g %>% distinct(genome, sys_id, type) %>% count(type, name = "systems")
top12 <- sysn %>% slice_max(systems, n = 12, with_ties = FALSE)
pb_data <- g %>% filter(type %in% top12$type) %>%
  count(type, partition) %>%
  group_by(type) %>% mutate(pct = 100 * n / sum(n)) %>% ungroup() %>%
  left_join(top12, by = "type") %>%
  mutate(label = gsub("_", " ", type),
         label = paste0(label, " (", systems, ")"),
         label = reorder(label, systems),
         partition = factor(partition, levels = rev(lev)))

pb <- ggplot(pb_data, aes(x = pct, y = label, fill = partition)) +
  geom_col(width = 0.75) +
  scale_fill_manual(values = cols, breaks = lev, name = "Partition") +
  scale_x_continuous(expand = c(0, 0), limits = c(0, 100)) +
  labs(title = "Most frequent system types (systems in brackets)",
       x = "Share of the type's genes (%)", y = NULL)

my_theme <- theme_classic(base_size = 9) +
  theme(axis.text = element_text(size = 7, colour = "black"),
        axis.title = element_text(size = 9),
        plot.title = element_text(size = 9, face = "plain"),
        plot.title.position = "plot",
        legend.title = element_text(size = 8), legend.text = element_text(size = 7))

fig <- (pa + pb + plot_layout(widths = c(0.8, 1.2), guides = "collect")) +
  plot_annotation(tag_levels = "a") &
  my_theme & theme(plot.tag = element_text(size = 10, face = "bold"), legend.position = "bottom")

# 6. Save into the Figures folder
fig_dir <- file.path(data_dir, "Figures")
dir.create(fig_dir, showWarnings = FALSE)
ggsave(file.path(fig_dir, "fig_step6_defense_pangenome.png"), fig,
       width = 7.2, height = 3.8, units = "in", dpi = 400)

cat("defense genes used:", n_def, "\n")
print(round(table(g$partition) / n_def * 100, 1))
fig   # shows the figure in the RStudio Plots pane
