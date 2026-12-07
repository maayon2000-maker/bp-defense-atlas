# fig_step26_defense_islands.R
# How are defense systems carried? A look at the RGPs (regions of genomic plasticity) that hold them.
#   a: defense-carrying RGPs by prophage evidence (geNomad)
#   b: defense systems per defense-carrying RGP (1, 2, 3, 4 or more)
#   c: for the spots with the most defense-carrying RGPs, % of the genomes of each lineage
#      that carry a defense system in that spot (is the same spot used in many lineages?)
# Input : pangenome_153/table/<genome>.tsv                    (PPanGGOLiN gene tables)
#         bp_defense_genes_pangenome.tsv                      (DefenseFinder genes, step 6)
#         genomad/out/<genome>/*_summary/*_virus_summary.tsv  (geNomad, step 12)
#         bp_lineage_table_iqtree.csv (step 19) or bp_lineage_table.csv (step 14), searched in all subfolders;
#         if neither exists, panel c shows all genomes as one group
# Output: Figures/fig_step26_defense_islands.png
#         bp_defense_rgp_table.csv      (one row per defense-carrying RGP)
#         bp_defense_rgp_summary.csv    (counts behind panels a and b)
#         bp_defense_spot_lineages.csv  (one row per spot: RGPs, genomes, lineages, types)
# Note  : descriptive only. "Inside a prophage" = the gene overlaps a geNomad provirus region by at
#         least 1 bp; these are predictions. The three classes in panel a only describe prophage
#         evidence: "no predicted prophage" does NOT show that the RGP is mobile, and it does not
#         exclude other mobile elements (integrases, insertion sequences, plasmids), which this
#         step does not search for. RGPs of related genomes are not independent: no p-values.

# 1. Install any missing packages (only the first time)
for (p in c("readr", "dplyr", "ggplot2", "patchwork")) {
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
}
library(readr); library(dplyr); library(ggplot2); library(patchwork)

data_dir <- "S:/Self Project/bp_defense_atlas"
fig_dir  <- file.path(data_dir, "Figures")
dir.create(fig_dir, showWarnings = FALSE)

# 2. Gene tables of all genomes (position, RGP, spot)
tabs <- list.files(file.path(data_dir, "pangenome_153", "table"),
                   pattern = "\\.tsv$", full.names = TRUE)
genes <- bind_rows(lapply(tabs, function(f) {
  read_tsv(f, col_select = c(gene, contig, start, stop, RGP, Spot),
           col_types = cols(.default = "c"), show_col_types = FALSE) %>%
    mutate(genome = sub("\\.tsv$", "", basename(f)))
}))
genes <- genes %>%
  mutate(g_start = pmin(as.numeric(start), as.numeric(stop)),
         g_end   = pmax(as.numeric(start), as.numeric(stop)))
cat("Genome tables:", length(tabs), "  genes:", nrow(genes), "\n")

# 3. geNomad proviruses (same reading as step 12)
vs <- list.files(file.path(data_dir, "genomad", "out"),
                 pattern = "_virus_summary\\.tsv$", recursive = TRUE, full.names = TRUE)
cat("Genomes with a geNomad result:", length(vs), "of", length(tabs), "\n")
pv <- bind_rows(lapply(vs, function(f) {
  x <- read_tsv(f, col_types = cols(.default = "c"), show_col_types = FALSE)
  if (nrow(x) == 0) return(NULL)
  x$genome <- basename(dirname(dirname(f)))
  x
}))
if (nrow(pv) == 0) pv <- tibble(topology = character(), seq_name = character(),
                                coordinates = character(), genome = character())
prov <- pv %>% filter(topology == "Provirus") %>%
  mutate(contig  = sub("\\|provirus_.*$", "", seq_name),
         p_start = as.numeric(sub("-.*$", "", coordinates)),
         p_end   = as.numeric(sub("^.*-", "", coordinates)))
genes$in_prophage <- FALSE
gl <- split(seq_len(nrow(genes)), genes$genome)
for (i in seq_len(nrow(prov))) {
  idx <- gl[[prov$genome[i]]]
  hit <- idx[genes$contig[idx] == prov$contig[i] &
             genes$g_start[idx] <= prov$p_end[i] & genes$g_end[idx] >= prov$p_start[i]]
  genes$in_prophage[hit] <- TRUE
}

# 4. Defense genes (same exact matches as steps 6, 9, 11, 12)
def_all <- read_tsv(file.path(data_dir, "bp_defense_genes_pangenome.tsv"),
                    col_types = cols(.default = "c"), show_col_types = FALSE) %>%
  filter(match_method == "exact_3prime") %>%
  distinct(pp_gene, sys_id, .keep_all = TRUE) %>%
  select(genome, sys_id, type, pp_gene)     # drop the file's own RGP/Spot columns: they come from the gene tables
def_gene <- def_all %>% distinct(pp_gene, .keep_all = TRUE) %>% select(pp_gene)
genes$is_def <- genes$gene %in% def_gene$pp_gene

# 5. One row per RGP, then keep the RGPs that carry defense
rgp <- genes %>% filter(!is.na(RGP)) %>%
  group_by(genome, RGP) %>%
  summarise(spot = ifelse(all(is.na(Spot)), NA_character_, first(na.omit(Spot))),
            n_genes = n(), n_prophage_genes = sum(in_prophage),
            n_def_genes = sum(is_def), def_in_prophage = any(is_def & in_prophage),
            .groups = "drop")
sys_per_rgp <- def_all %>%
  left_join(select(genes, genome, gene, RGP), by = c("genome", "pp_gene" = "gene")) %>%
  filter(!is.na(RGP)) %>%
  group_by(genome, RGP) %>%
  summarise(n_systems = n_distinct(sys_id), types = paste(sort(unique(type)), collapse = "; "),
            .groups = "drop")
drgp <- rgp %>% filter(n_def_genes > 0) %>%
  left_join(sys_per_rgp, by = c("genome", "RGP")) %>%
  mutate(n_systems = ifelse(is.na(n_systems), 0L, n_systems),
         prophage_class = case_when(
           def_in_prophage           ~ "Defense gene inside a predicted prophage",
           n_prophage_genes > 0      ~ "RGP overlaps a prophage, defense gene outside it",
           TRUE                      ~ "No predicted prophage in the RGP"))
# Lineage table: look in the project folder and all its subfolders (IQ-TREE table first, then FastTree)
found <- c(list.files(data_dir, pattern = "^bp_lineage_table_iqtree\\.csv$", recursive = TRUE, full.names = TRUE),
           list.files(data_dir, pattern = "^bp_lineage_table\\.csv$",        recursive = TRUE, full.names = TRUE))
if (length(found) > 0) {
  cat("Lineage table used:", found[1], "\n")
  lin <- read_csv(found[1], show_col_types = FALSE) %>% select(genome, lineage)
} else {
  cat("NOTE: no lineage table found; panel c will show all genomes as one group.\n")
  lin <- tibble(genome = unique(genes$genome), lineage = "all")
}
drgp <- left_join(drgp, lin, by = "genome")
write.csv(drgp, file.path(data_dir, "bp_defense_rgp_table.csv"), row.names = FALSE)

cat("\nRGPs in total:", nrow(rgp), "  RGPs carrying defense:", nrow(drgp),
    "  (", round(100 * nrow(drgp) / nrow(rgp), 1), "% )\n")
cat("Median genes per RGP: defense-carrying", median(drgp$n_genes),
    " | other RGPs", median(rgp$n_genes[rgp$n_def_genes == 0]), "\n")

# 6. Panel a table: prophage evidence
cls_levels <- c("Defense gene inside a predicted prophage",
                "RGP overlaps a prophage, defense gene outside it",
                "No predicted prophage in the RGP")
ta <- drgp %>% count(prophage_class) %>%
  mutate(pct = round(100 * n / sum(n), 1),
         prophage_class = factor(prophage_class, levels = cls_levels)) %>%
  arrange(prophage_class)
cat("\nDefense-carrying RGPs by prophage evidence:\n"); print(as.data.frame(ta))

# 7. Panel b table: defense systems per RGP
tb <- drgp %>% mutate(k = ifelse(n_systems >= 4, "4+", as.character(n_systems))) %>%
  count(k) %>% mutate(pct = round(100 * n / sum(n), 1),
                      k = factor(k, levels = c("0", "1", "2", "3", "4+"))) %>% arrange(k)
cat("\nDefense systems per defense-carrying RGP:\n"); print(as.data.frame(tb))
write.csv(bind_rows(mutate(ta, panel = "a_prophage_class", level = as.character(prophage_class)) %>%
                      select(panel, level, n, pct),
                    mutate(tb, panel = "b_systems_per_rgp", level = as.character(k)) %>%
                      select(panel, level, n, pct)),
          file.path(data_dir, "bp_defense_rgp_summary.csv"), row.names = FALSE)

# 8. Spots: how many lineages use the same spot for defense?
n_lin <- table(lin$lineage)
sp <- drgp %>% filter(!is.na(spot), !is.na(lineage))
per_spot <- sp %>% group_by(spot) %>%
  summarise(defense_rgps = n(), genomes = n_distinct(genome),
            lineages = n_distinct(lineage), n_types = n_distinct(unlist(strsplit(types, "; "))),
            .groups = "drop") %>% arrange(desc(defense_rgps))
cat("\nSpots with defense-carrying RGPs:", nrow(per_spot), "\n")
cat("Top spots:\n"); print(as.data.frame(head(per_spot, 10)))
write.csv(per_spot, file.path(data_dir, "bp_defense_spot_lineages.csv"), row.names = FALSE)

top <- head(per_spot$spot, 8)
tc <- sp %>% filter(spot %in% top) %>% group_by(spot, lineage) %>%
  summarise(g = n_distinct(genome), .groups = "drop") %>%
  mutate(pct = 100 * g / as.numeric(n_lin[lineage]))
grid <- expand.grid(spot = top, lineage = names(n_lin), stringsAsFactors = FALSE)
tc <- left_join(grid, tc, by = c("spot", "lineage")) %>%
  mutate(pct = ifelse(is.na(pct), 0, pct), g = ifelse(is.na(g), 0L, g),
         spot = factor(spot, levels = rev(top)),
         lineage = factor(lineage, levels = sort(names(n_lin))),
         txt = ifelse(g > 0, sprintf("%.0f", pct), ""))
xlab <- setNames(paste0(sort(names(n_lin)), "\n(n=", as.numeric(n_lin[sort(names(n_lin))]), ")"),
                 sort(names(n_lin)))

# 9. Figure
th <- theme_classic(base_size = 8) +
  theme(axis.text = element_text(size = 7, colour = "black"),
        axis.title = element_text(size = 8),
        plot.tag = element_text(face = "bold", size = 9))
pa <- ggplot(ta, aes(x = pct, y = factor(prophage_class, levels = rev(cls_levels)))) +
  geom_col(fill = "#D55E00", width = 0.65) +
  geom_text(aes(label = paste0("n=", n)), hjust = -0.1, size = 2.5) +
  scale_x_continuous(limits = c(0, 100), breaks = seq(0, 100, 25), expand = c(0, 0)) +
  scale_y_discrete(labels = function(x) sub(", defense gene", ",\ndefense gene", x)) +
  labs(x = "% of defense-carrying RGPs", y = NULL) + th
pb <- ggplot(tb, aes(x = k, y = n)) +
  geom_col(fill = "#10345E", width = 0.65) +
  geom_text(aes(label = n), vjust = -0.4, size = 2.5) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
  labs(x = "Defense systems in the RGP", y = "Defense-carrying RGPs") + th
pc <- ggplot(tc, aes(lineage, spot, fill = pct)) +
  geom_tile(colour = "white", linewidth = 0.4) +
  geom_text(aes(label = txt, colour = pct > 60), size = 2.5, show.legend = FALSE) +
  scale_colour_manual(values = c("TRUE" = "white", "FALSE" = "black")) +
  scale_fill_gradient(low = "grey95", high = "#D55E00", limits = c(0, 100),
                      name = "% of genomes\nof the lineage") +
  scale_x_discrete(labels = xlab) +
  labs(x = NULL, y = "Spot (most defense-carrying RGPs first)") + th

p <- ((pa | pb) / pc) + plot_layout(heights = c(1, 1.25)) + plot_annotation(tag_levels = "a")
ggsave(file.path(fig_dir, "fig_step26_defense_islands.png"), p,
       width = 7.2, height = 6.2, dpi = 400)
cat("\nSaved figure to Figures.\n")
