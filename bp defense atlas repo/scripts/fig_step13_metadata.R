# fig_step13_metadata.R
# Where do the 153 genomes come from, and how does defense content vary by region?
#   a: number of defense systems per genome, by region (each dot = one genome)
#   b: core-genome tree with the region of each genome as a colour strip
# Input : bp_metadata_153.tsv                (NCBI datasets + dataformat, made in Ubuntu)
#         bp_defense_genes_pangenome.tsv     (made by map_defense_to_pangenome.py)
#         bp_core_tree.nwk                   (FastTree tree, made in Ubuntu)
# Output: Figures/fig_step13_metadata.png
#         bp_metadata_clean.csv              (cleaned metadata + defense counts)
# Note  : descriptive only. Public genomes are not a random sample, metadata are
#         entered by the submitters, and related genomes share defense content, so
#         no p-values are given.

# 1. Install any missing packages (only the first time)
for (p in c("readr", "dplyr", "ggplot2", "patchwork", "ape", "phangorn")) {
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
}
if (!requireNamespace("ggtree", quietly = TRUE)) {
  if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
  BiocManager::install("ggtree")
}
library(readr); library(dplyr); library(ggplot2); library(patchwork)
library(ape); library(phangorn); library(ggtree)

data_dir <- "S:/Self Project/bp_defense_atlas"
fig_dir  <- file.path(data_dir, "Figures")
dir.create(fig_dir, showWarnings = FALSE)

# 2. Read the metadata (columns are taken by position, in the order we asked for)
meta <- read_tsv(file.path(data_dir, "bp_metadata_153.tsv"),
                 col_types = cols(.default = "c"), show_col_types = FALSE)
stopifnot(ncol(meta) == 9)
names(meta) <- c("genome", "organism", "strain", "geo", "date",
                 "host", "source", "level", "submitter")
cat("Genomes in metadata:", nrow(meta), "\n")

# 3. Clean: country = text before ":" in the location; empty/missing words become NA
bad <- c("", "missing", "not applicable", "not collected", "not provided",
         "unknown", "na", "n/a", "restricted access")
sea <- c("Vietnam", "Thailand", "Malaysia", "Singapore", "Cambodia", "Laos",
         "Indonesia", "Philippines", "Myanmar")
sas <- c("India", "Sri Lanka", "Bangladesh", "Pakistan", "Nepal")
oce <- c("Australia", "New Caledonia", "Papua New Guinea", "Micronesia")
eas <- c("China", "Taiwan", "Hong Kong", "Japan")
afr <- c("Ghana", "Kenya", "Gabon", "Uganda", "Madagascar", "Nigeria", "Tanzania",
         "South Africa")
ame <- c("USA", "Brazil", "Mexico", "Panama", "Venezuela", "Ecuador", "Peru", "Guadeloupe",
         "Martinique", "Trinidad and Tobago", "Aruba", "Costa Rica", "Guatemala")
meta <- meta %>% mutate(
  country = trimws(sub(":.*$", "", trimws(geo))),
  country = ifelse(is.na(country) | tolower(country) %in% bad, NA, country),
  country = ifelse(country == "Viet Nam", "Vietnam", country),
  region  = case_when(is.na(country)    ~ "Unknown",
                      country %in% sea  ~ "Southeast Asia",
                      country %in% sas  ~ "South Asia",
                      country %in% eas  ~ "East Asia",
                      country %in% oce  ~ "Oceania",
                      country %in% afr  ~ "Africa",
                      country %in% ame  ~ "Americas",
                      TRUE              ~ "Other"),
  year = suppressWarnings(as.integer(sub(".*?((19|20)[0-9]{2}).*", "\\1", date, perl = TRUE))))

cat("\nGenomes per country:\n");  print(as.data.frame(count(meta, country, sort = TRUE)))
cat("\nCountries put under 'Other' (tell Claude if one belongs in a region):\n")
print(sort(unique(meta$country[meta$region == "Other"])))
cat("\nGenomes per region:\n");   print(as.data.frame(count(meta, region, sort = TRUE)))
cat("\nCollection year: known for", sum(!is.na(meta$year)), "genomes; range",
    paste(range(meta$year, na.rm = TRUE), collapse = "-"), "\n")
cat("\nTop sources:\n"); print(as.data.frame(head(count(meta, source, sort = TRUE), 8)))
cat("\nTop hosts:\n");   print(as.data.frame(head(count(meta, host, sort = TRUE), 8)))

# 4. Defense systems per genome (a genome with none counts as 0)
d <- read_tsv(file.path(data_dir, "bp_defense_genes_pangenome.tsv"),
              show_col_types = FALSE) %>% distinct(genome, sys_id, type)
per_g <- d %>% group_by(genome) %>%
  summarise(n_systems = n(), n_types = n_distinct(type), .groups = "drop")
meta <- meta %>% left_join(per_g, by = "genome") %>%
  mutate(n_systems = coalesce(n_systems, 0L), n_types = coalesce(n_types, 0L))
by_region <- meta %>% group_by(region) %>%
  summarise(genomes = n(), median_systems = median(n_systems),
            q1 = quantile(n_systems, 0.25), q3 = quantile(n_systems, 0.75),
            min = min(n_systems), max = max(n_systems), .groups = "drop") %>%
  arrange(desc(genomes))
cat("\nDefense systems per genome, by region:\n"); print(as.data.frame(by_region))
write.csv(meta, file.path(data_dir, "bp_metadata_clean.csv"), row.names = FALSE)

# 5. Figure
pal <- c("Southeast Asia" = "#E69F00", "South Asia" = "#56B4E9", "Oceania" = "#009E73",
         "Africa" = "#F0E442", "Americas" = "#0072B2", "East Asia" = "#CC79A7",
         "Other" = "#D55E00",
         "Unknown" = "grey60")
# order: largest regions first, "Other" and "Unknown" last; two-word names split over two lines
lev <- c(setdiff(by_region$region, c("Other", "Unknown")),
         intersect(c("Other", "Unknown"), by_region$region))
n_reg <- setNames(by_region$genomes, by_region$region)
lab <- setNames(paste0(sub(" ", "\n", lev), "\n(n=", n_reg[lev], ")"), lev)
meta$region_f <- factor(meta$region, levels = lev)
pa <- ggplot(meta, aes(region_f, n_systems, colour = region)) +
  geom_jitter(width = 0.15, height = 0, size = 1, alpha = 0.7) +
  stat_summary(fun = median, geom = "crossbar", width = 0.5, linewidth = 0.3,
               colour = "black") +
  scale_colour_manual(values = pal, guide = "none") +
  scale_x_discrete(labels = lab) +
  labs(x = NULL, y = "Defense systems per genome") +
  theme_classic(base_size = 8) +
  theme(axis.text.x = element_text(size = 6))

tree <- read.tree(file.path(data_dir, "bp_core_tree.nwk"))
tree$node.label <- NULL
tree <- multi2di(tree); tree <- midpoint(tree)
rg <- data.frame(Region = factor(meta$region[match(tree$tip.label, meta$genome)],
                                 levels = names(pal)),
                 row.names = tree$tip.label)
pb <- gheatmap(ggtree(tree, linewidth = 0.25), rg, width = 0.1, color = NA,
               colnames = FALSE) +
  scale_fill_manual(values = pal, name = NULL, na.value = "white", drop = FALSE) +
  theme(legend.position = "bottom", legend.key.size = unit(3, "mm"),
        legend.text = element_text(size = 6))

fig <- pa + pb + plot_layout(widths = c(1.2, 1)) + plot_annotation(tag_levels = "a")
ggsave(file.path(fig_dir, "fig_step13_metadata.png"), fig,
       width = 7.2, height = 4.2, dpi = 400)
cat("Saved figure to Figures.\n")
