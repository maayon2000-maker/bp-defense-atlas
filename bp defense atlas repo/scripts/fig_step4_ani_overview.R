# fig_step4_ani_overview.R
# Step 4: how similar are the 227 B. pseudomallei genomes (ANI), and how many remain
# if we remove near-identical ones at different thresholds?
# Input : skani_ani.txt (made by skani triangle), in your project folder
# Output: Figures/fig_step4_ani_overview.png

# 1. Install any missing packages (only the first time)
for (p in c("ggplot2", "patchwork", "dplyr")) {
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
}
library(ggplot2); library(patchwork); library(dplyr)

# 2. Project folder
data_dir <- "S:/Self Project/bp_defense_atlas"
setwd(data_dir)

# 3. Read skani's triangle file: line 1 = number of genomes, then one row per genome
lines <- readLines("skani_ani.txt")
n <- as.integer(lines[1])
rows <- strsplit(lines[2:(n + 1)], "\t")
M <- matrix(NA_real_, n, n)
for (i in seq_len(n)) {
  v <- as.numeric(rows[[i]][-1])
  if (length(v) > 0) M[i, seq_along(v)] <- v
}
M[upper.tri(M)] <- t(M)[upper.tri(M)]
diag(M) <- 100
pair_ani <- M[lower.tri(M)]

# 4. Panel a data: number of genome pairs in each 0.02-wide ANI bin
bins <- data.frame(ani = pair_ani) %>%
  mutate(bin = floor((ani - 99) / 0.02)) %>%
  count(bin, name = "pairs") %>%
  mutate(x = 99 + bin * 0.02 + 0.01)

# 5. Panel b data: genomes kept (one per group) at each ANI threshold
hc <- hclust(as.dist(100 - M), method = "complete")
thr <- seq(99.0, 100, by = 0.01)
kept <- data.frame(thr = thr,
                   kept = sapply(thr, function(t) length(unique(cutree(hc, h = 100 - t + 1e-9)))))
marks <- kept %>% filter(abs(thr - 99.9) < 1e-6 | abs(thr - 99.99) < 1e-6)

pa <- ggplot(bins, aes(x = x, y = pairs)) +
  geom_vline(xintercept = c(99.9, 99.99), linetype = "dashed", colour = "grey50", linewidth = 0.4) +
  geom_point(colour = "#4C72B0", size = 1.2) +
  annotate("text", x = 99.89, y = 4000, label = "99.9", hjust = 1, size = 2.5) +
  annotate("text", x = 100.0, y = 4000, label = "99.99", hjust = 0, size = 2.5) +
  scale_y_log10(breaks = c(1, 10, 100, 1000), labels = c("1", "10", "100", "1000"),
                limits = c(0.8, 6000)) +
  scale_x_continuous(limits = c(99, 100.1), breaks = c(99, 99.5, 100)) +
  labs(title = paste0("Pairwise ANI, median ", sprintf("%.2f", median(pair_ani)), "%"),
       x = "ANI between two genomes (%)", y = "Genome pairs (log scale)")

pb <- ggplot(kept, aes(x = thr, y = kept)) +
  geom_line(colour = "#4C72B0", linewidth = 0.6) +
  geom_point(data = marks, colour = "#4C72B0", size = 1.8) +
  geom_text(data = marks, aes(label = kept), vjust = -0.9, size = 2.8) +
  scale_x_continuous(breaks = c(99, 99.5, 100)) +
  scale_y_continuous(limits = c(0, n * 1.05), expand = expansion(mult = c(0, 0))) +
  labs(title = "Genomes kept after removing near-identical ones",
       x = "ANI threshold for 'same strain' (%)", y = "Genomes kept")

my_theme <- theme_classic(base_size = 9) +
  theme(axis.text = element_text(size = 7, colour = "black"),
        axis.title = element_text(size = 9),
        plot.title = element_text(size = 9, face = "plain"),
        plot.title.position = "plot")

fig <- (pa + pb) + plot_annotation(tag_levels = "a") &
  my_theme & theme(plot.tag = element_text(size = 10, face = "bold"))

# 6. Save into the Figures folder
fig_dir <- file.path(data_dir, "Figures")
dir.create(fig_dir, showWarnings = FALSE)
ggsave(file.path(fig_dir, "fig_step4_ani_overview.png"), fig,
       width = 7.2, height = 3.6, units = "in", dpi = 400)

cat("genomes:", n, " pairs:", length(pair_ani), "\n")
print(marks)
fig   # shows the figure in the RStudio Plots pane
