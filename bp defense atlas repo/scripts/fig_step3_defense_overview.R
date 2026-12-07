# Step 3 figure: defense systems in 227 B. pseudomallei genomes
# Input : bp_systems_all.tsv (made by merge_systems.py)
# Output: fig_step3_defense_overview.png, saved in the same folder

# ---- 1. Install the packages once, if they are missing ----
needed <- c("ggplot2", "patchwork", "readr", "dplyr")
for (p in needed) {
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
}
library(ggplot2)    # draws the figure
library(patchwork)  # puts two panels side by side
library(readr)      # reads the .tsv file
library(dplyr)      # counts and groups rows

# ---- 2. Go to the folder that holds the table ----
data_dir <- "S:/Self Project/bp_defense_atlas"
setwd(data_dir)

# ---- 3. Read the table ----
d <- read_tsv("bp_systems_all.tsv", show_col_types = FALSE)
d <- distinct(d)   # DefenseFinder listed 19 systems twice (identical rows); keep one copy of each
n_genomes <- n_distinct(d$genome)

# ---- 4. Panel a: how many defense systems per genome ----
per_genome <- d %>% count(genome, name = "n_systems")
title_a <- paste0("Median ", median(per_genome$n_systems), " systems per genome (range ",
                  min(per_genome$n_systems), " to ", max(per_genome$n_systems), ")")

pa <- ggplot(per_genome, aes(x = n_systems)) +
  geom_bar(fill = "#4C72B0", width = 0.8) +
  scale_x_continuous(breaks = seq(0, 20, 5)) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  labs(title = title_a, x = "Defense systems per genome", y = "Number of genomes")

# ---- 5. Panel b: share of genomes carrying each system type ----
prev <- d %>%
  distinct(genome, type) %>%          # one row per genome-and-type pair
  count(type, name = "n_with") %>%    # how many genomes carry each type
  mutate(pct = 100 * n_with / n_genomes,
         type = gsub("_", " ", type)) %>%
  slice_max(n_with, n = 15, with_ties = FALSE) %>%   # keep the 15 largest
  mutate(type = reorder(type, pct))

pb <- ggplot(prev, aes(x = pct, y = type)) +
  geom_col(fill = "#4C72B0", width = 0.75) +
  scale_x_continuous(limits = c(0, 100), expand = expansion(mult = c(0, 0.02))) +
  labs(title = "The 15 most common types, by share of genomes",
       x = "Genomes carrying the type (%)", y = NULL)

# ---- 6. Style, combine and save ----
my_theme <- theme_classic(base_size = 9) +
  theme(axis.text = element_text(size = 7, colour = "black"),
        axis.title = element_text(size = 9),
        plot.title = element_text(size = 9, face = "plain"),
        plot.title.position = "plot")

fig <- (pa + pb + plot_layout(widths = c(0.9, 1.1))) +
  plot_annotation(tag_levels = "a") &
  my_theme & theme(plot.tag = element_text(size = 10, face = "bold"))

fig_dir <- file.path(data_dir, "Figures")
dir.create(fig_dir, showWarnings = FALSE)
ggsave(file.path(fig_dir, "fig_step3_defense_overview.png"), fig,
       width = 7.2, height = 3.6, units = "in", dpi = 400)

# ---- 7. Print the numbers behind the figure ----
cat("genomes:", n_genomes, " systems:", nrow(d), "\n")
print(as.data.frame(prev))
