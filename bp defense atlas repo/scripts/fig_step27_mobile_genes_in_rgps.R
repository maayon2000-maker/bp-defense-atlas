# fig_step27_mobile_genes_in_rgps.R
# Do defense-carrying RGPs contain mobile-element genes (integrase, transposase, conjugation)?
# Source of the gene annotation: geNomad's own gene table (<genome>_genes.tsv), which you already
# have from step 12. No new software is needed.
#   a: % of RGPs with at least one gene of each class, defense-carrying RGPs vs other RGPs
#   b: the same "any mobile gene" percentage inside three RGP size classes (small / medium / large)
# Input : pangenome_153/table/<genome>.tsv                      (PPanGGOLiN gene tables)
#         bp_defense_genes_pangenome.tsv                        (DefenseFinder genes, step 6)
#         genomad/out/<genome>/*_annotate/*_genes.tsv           (geNomad gene annotation, step 12 run)
# Output: Figures/fig_step27_mobile_genes_in_rgps.png
#         bp_mobile_rgp_table.csv          (one row per RGP: size, defense yes/no, mobile gene counts)
#         bp_mobile_rgp_summary.csv        (the numbers behind the figure)
#         bp_mobile_terms_found.csv        (every annotation text that was counted, with its class)
# Note  : descriptive only. The classes come from keywords in geNomad's gene descriptions, so they are a
#         first screen, not a dedicated insertion-sequence search (a tool such as ISEScan would be more
#         sensitive). "No mobile gene found" does not prove an RGP is not mobile. Large RGPs contain more
#         genes and therefore more chances of a hit, so panel b compares RGPs of similar size. RGPs of
#         related genomes are not independent: no p-values.

# 1. Packages (only the first time something is installed)
for (p in c("readr", "dplyr", "ggplot2", "patchwork")) {
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
}
library(readr); library(dplyr); library(ggplot2); library(patchwork)

data_dir <- "S:/Self Project/bp_defense_atlas"
fig_dir  <- file.path(data_dir, "Figures")
dir.create(fig_dir, showWarnings = FALSE)

# 2. geNomad gene tables: do they exist?
gfiles <- list.files(file.path(data_dir, "genomad", "out"), pattern = "_genes\\.tsv$",
                     recursive = TRUE, full.names = TRUE)
cat("geNomad gene tables found:", length(gfiles), "\n")
if (length(gfiles) == 0) {
  cat("\nSTOP: no *_genes.tsv files under genomad/out. Paste this line here and I will give you a fix:\n")
  cat("  ", paste(head(list.files(file.path(data_dir, "genomad", "out"), recursive = TRUE), 8), collapse = " | "), "\n")
  stop("no geNomad gene tables", call. = FALSE)
}
cat("Columns in the first file:", paste(names(read_tsv(gfiles[1], n_max = 1, show_col_types = FALSE)), collapse = ", "), "\n")

# 3. PPanGGOLiN gene tables -> RGP coordinates and size
tabs <- list.files(file.path(data_dir, "pangenome_153", "table"), pattern = "\\.tsv$", full.names = TRUE)
genes <- bind_rows(lapply(tabs, function(f) {
  read_tsv(f, col_select = c(gene, contig, start, stop, RGP),
           col_types = cols(.default = "c"), show_col_types = FALSE) %>%
    mutate(genome = sub("\\.tsv$", "", basename(f)))
})) %>% mutate(g_start = pmin(as.numeric(start), as.numeric(stop)),
               g_end   = pmax(as.numeric(start), as.numeric(stop)))
rgp <- genes %>% filter(!is.na(RGP)) %>%
  group_by(genome, RGP) %>%
  summarise(contig = first(contig), r_start = min(g_start), r_end = max(g_end),
            n_genes = n(), .groups = "drop")
cat("RGPs:", nrow(rgp), "\n")

# 4. Which RGPs carry defense (same exact matches as steps 6, 9, 12, 26)
def_all <- read_tsv(file.path(data_dir, "bp_defense_genes_pangenome.tsv"),
                    col_types = cols(.default = "c"), show_col_types = FALSE) %>%
  filter(match_method == "exact_3prime") %>%
  distinct(pp_gene, sys_id, .keep_all = TRUE) %>%
  select(genome, pp_gene)
def_rgp <- def_all %>%
  left_join(select(genes, genome, gene, RGP), by = c("genome", "pp_gene" = "gene")) %>%
  filter(!is.na(RGP)) %>% distinct(genome, RGP) %>% mutate(defense = TRUE)
rgp <- rgp %>% left_join(def_rgp, by = c("genome", "RGP")) %>%
  mutate(defense = !is.na(defense))
cat("Defense-carrying RGPs:", sum(rgp$defense), " other RGPs:", sum(!rgp$defense), "\n")

# 5. Mobile-element genes from geNomad's annotation
class_of <- function(txt, conj) {
  # Keywords were checked against the annotation texts found in the real geNomad tables.
  # Left out on purpose: XerC/XerD (chromosome housekeeping), Holliday junction resolvases and phage
  # RecT/RecA-like recombinases (DNA repair / phage recombination), sucrose invertases, and genes that
  # only carry a generic conjugation-scan flag with no mobile-element wording in the description.
  t <- tolower(ifelse(is.na(txt), "", txt))
  not_mobile <- grepl("xerc|xerd|holliday|levansucrase|alkaline and neutral invertase|mitochondrial resolvase|rusa|rect family|reca/rada", t)
  integr <- !not_mobile & grepl("integrase|excisionase|site-specific (dna )?recombinase|resolvase, n[- ]terminal|dna invertase", t)
  transp <- grepl("transposase|insertion sequence|transposon|\\bis[0-9]+\\b", t)
  conjug <- grepl("conjugal|conjugative|conjugation|relaxase|mobilisation|mobilization|type[- ]iv secret|virb[0-9]+|vird[0-9]+|\\btrb[a-z]|\\btra[a-z](_|\\b)|\\bmob[a-z]\\b", t)
  ifelse(integr, "Integrase / recombinase",
         ifelse(transp, "Transposase / IS",
                ifelse(conjug, "Conjugation / relaxase", NA_character_)))
}
mob <- bind_rows(lapply(gfiles, function(f) {
  x <- read_tsv(f, col_types = cols(.default = "c"), show_col_types = FALSE)
  if (nrow(x) == 0) return(NULL)
  if (!"annotation_description" %in% names(x)) x$annotation_description <- NA_character_
  if (!"annotation_conjscan"    %in% names(x)) x$annotation_conjscan    <- NA_character_
  data.frame(genome = basename(dirname(dirname(f))),
             contig = sub("_[0-9]+$", "", x$gene),
             g_start = pmin(as.numeric(x$start), as.numeric(x$end)),
             g_end   = pmax(as.numeric(x$start), as.numeric(x$end)),
             desc = x$annotation_description,
             mclass = class_of(x$annotation_description, x$annotation_conjscan),
             stringsAsFactors = FALSE)
}))
cat("geNomad genes read:", nrow(mob), " counted as mobile:", sum(!is.na(mob$mclass)), "\n")
mob <- mob %>% filter(!is.na(mclass))
cat("\nMobile genes per class:\n"); print(table(mob$mclass))
terms <- mob %>% count(mclass, desc, sort = TRUE)
write.csv(terms, file.path(data_dir, "bp_mobile_terms_found.csv"), row.names = FALSE)
cat("\nMost common annotation texts counted (check they make sense):\n")
print(as.data.frame(head(terms, 12)))

# 6. Count mobile genes inside each RGP (gene overlaps the RGP on the same contig)
cls <- c("Integrase / recombinase", "Transposase / IS", "Conjugation / relaxase")
for (cl in cls) rgp[[cl]] <- 0L
ml <- split(seq_len(nrow(mob)), mob$genome)
for (i in seq_len(nrow(rgp))) {
  idx <- ml[[rgp$genome[i]]]
  if (is.null(idx)) next
  hit <- idx[mob$contig[idx] == rgp$contig[i] &
             mob$g_start[idx] <= rgp$r_end[i] & mob$g_end[idx] >= rgp$r_start[i]]
  if (length(hit) == 0) next
  for (cl in cls) rgp[[cl]][i] <- sum(mob$mclass[hit] == cl)
}
rgp$any_mobile <- rowSums(rgp[, cls]) > 0
cat("\nMobile genes that fall inside an RGP:", sum(rgp[, cls]), "of", nrow(mob), "\n")
if (sum(rgp$any_mobile) == 0) cat("WARNING: no RGP got a mobile gene. Contig names may differ between geNomad and PPanGGOLiN.\n")
rgp$group <- ifelse(rgp$defense, "Defense-carrying RGPs", "Other RGPs")
rgp$size_class <- cut(rgp$n_genes, breaks = c(0, 14, 30, Inf), labels = c("small\n(<15 genes)", "medium\n(15-30 genes)", "large\n(>30 genes)"))
write.csv(rgp, file.path(data_dir, "bp_mobile_rgp_table.csv"), row.names = FALSE)

# 7. Summary tables
cat("\nMedian genes per RGP:\n"); print(as.data.frame(rgp %>% group_by(group) %>% summarise(rgps = n(), median_genes = median(n_genes))))
ta <- bind_rows(lapply(c(cls, "Any of the three"), function(cl) {
  rgp %>% group_by(group) %>%
    summarise(rgps = n(), with_gene = sum(if (cl == "Any of the three") any_mobile else .data[[cl]] > 0), .groups = "drop") %>%
    mutate(class = cl, pct = round(100 * with_gene / rgps, 1))
}))
cat("\n% of RGPs with at least one mobile gene:\n"); print(as.data.frame(ta))
tb <- rgp %>% group_by(size_class, group) %>%
  summarise(rgps = n(), with_gene = sum(any_mobile), .groups = "drop") %>%
  mutate(pct = round(100 * with_gene / rgps, 1))
cat("\n% of RGPs with any mobile gene, by RGP size:\n"); print(as.data.frame(tb))
write.csv(bind_rows(mutate(ta, panel = "a_by_class"),
                    mutate(tb, panel = "b_by_size", class = as.character(size_class))),
          file.path(data_dir, "bp_mobile_rgp_summary.csv"), row.names = FALSE)

# 8. Figure
th <- theme_classic(base_size = 8) +
  theme(axis.text = element_text(size = 7, colour = "black"), axis.title = element_text(size = 8),
        plot.tag = element_text(face = "bold", size = 9), legend.position = "top",
        legend.title = element_blank(), legend.key.size = unit(0.35, "cm"))
cols2 <- c("Defense-carrying RGPs" = "#D55E00", "Other RGPs" = "grey65")
ta$class <- factor(ta$class, levels = c(cls, "Any of the three"))
pa <- ggplot(ta, aes(class, pct, fill = group)) +
  geom_col(position = position_dodge(0.75), width = 0.7) +
  geom_text(aes(label = with_gene), position = position_dodge(0.75), vjust = -0.4, size = 2.3) +
  scale_fill_manual(values = cols2) +
  scale_x_discrete(labels = function(x) sub(" / ", " /\n", sub("Any of the three", "Any of\nthe three", x))) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
  labs(x = NULL, y = "% of RGPs with the gene class") + th
pb <- ggplot(tb, aes(size_class, pct, fill = group)) +
  geom_col(position = position_dodge(0.75), width = 0.7) +
  geom_text(aes(label = paste0(with_gene, "/", rgps)), position = position_dodge(0.75), vjust = -0.4, size = 2.3) +
  scale_fill_manual(values = cols2) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
  labs(x = "RGP size", y = "% of RGPs with any mobile gene") + th
p <- (pa | pb) + plot_layout(guides = "collect", widths = c(1.4, 1)) &
  theme(legend.position = "top")
p <- p + plot_annotation(tag_levels = "a")
ggsave(file.path(fig_dir, "fig_step27_mobile_genes_in_rgps.png"), p, width = 7.2, height = 3.6, dpi = 400)
cat("\nSaved figure to Figures.\n")
