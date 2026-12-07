# fig_step4_ani_heatmap.R
# Heatmap of pairwise ANI between all 227 B. pseudomallei genomes.
# Genomes are ordered by complete-linkage clustering so near-identical genomes sit together.
# Input : skani_ani.txt (in your project folder)
# Output: Figures/fig_step4_ani_heatmap.png

# 1. Install any missing packages (only the first time)
for (p in c("ggplot2", "dplyr")) {
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
}
library(ggplot2); library(dplyr)

# 2. Project folder
data_dir <- "S:/Self Project/bp_defense_atlas"
setwd(data_dir)

# 3. Read skani's triangle file and rebuild the full matrix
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

# 4. Order genomes so similar ones are neighbours (complete linkage on 100 - ANI)
ord <- hclust(as.dist(100 - M), method = "complete")$order
Mo <- M[ord, ord]

# 5. Long table, with ANI sorted into bins that match the thresholds used in the text
long <- expand.grid(x = seq_len(n), y = seq_len(n))
long$ani <- as.vector(Mo)
lev <- c("< 99.5", "99.5 - 99.8", "99.8 - 99.9", "99.9 - 99.99", ">= 99.99")
long$bin <- cut(long$ani, breaks = c(-Inf, 99.5, 99.8, 99.9, 99.99 - 1e-9, Inf),
                labels = lev, right = FALSE)
cols <- c("#EAF1F8", "#B9D2E8", "#7FAED3", "#3F7DB5", "#10345E")
names(cols) <- lev

fig <- ggplot(long, aes(x = x, y = y, fill = bin)) +
  geom_raster() +
  scale_fill_manual(values = cols, name = "ANI (%)", drop = FALSE) +
  scale_x_continuous(expand = c(0, 0)) +
  scale_y_reverse(expand = c(0, 0)) +
  coord_fixed() +
  labs(x = paste0("Genomes (n = ", n, ", ordered by similarity)"), y = "Genomes") +
  theme_classic(base_size = 9) +
  theme(axis.text = element_blank(), axis.ticks = element_blank(),
        axis.title = element_text(size = 9),
        legend.title = element_text(size = 8), legend.text = element_text(size = 7),
        axis.line = element_blank(),
        panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.4))

# 6. Save into the Figures folder
fig_dir <- file.path(data_dir, "Figures")
dir.create(fig_dir, showWarnings = FALSE)
ggsave(file.path(fig_dir, "fig_step4_ani_heatmap.png"), fig,
       width = 5.2, height = 4.4, units = "in", dpi = 400)

print(table(long$bin[long$x < long$y]))   # pairs per bin (each pair once)
fig   # shows the figure in the RStudio Plots pane
