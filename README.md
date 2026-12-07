Anti-phage defense systems in Burkholderia pseudomallei: code for the genome atlas

Code and tables for a descriptive study of how anti-phage defense systems are carried in 153 public B. pseudomallei genomes (de-replicated from 227): how many lie in regions of genomic plasticity (RGPs), whether a few insertion spots hold most of them, and what evidence there is for mobile elements.

All results are computational predictions. Nothing here was tested in the laboratory.

Manuscript: in preparation
Archive (Zenodo DOI): to be added after the first release
Author: Mohammad Motahar Hossain Ayon, BRAC University, Dhaka, Bangladesh
1. What is in this repository

All files sit together in the main folder of this repository:

the 32 scripts (.R, .py, .sh), one per analysis step, named as in section 4
Table_S1_genomes.csv and Table_S1_genomes.xlsx: all 227 accessions; the 153-genome main set and the 125-genome sensitivity set are marked; BioSample details of the 153
the small result tables written by the scripts (.csv, listed in section 5)

Large intermediate files (genome FASTA files, PPanGGOLiN, PADLOC and geNomad output folders, the IQ-TREE run) are not stored here. They can be remade with the commands in section 4.

2. The data
227 public B. pseudomallei assemblies from the NCBI Datasets genome website (taxon ID 28450), downloaded on 4 December 2026. Filters: annotated genomes; atypical genomes excluded; genomes from large multi-isolate projects excluded; assembly level chromosome or complete.
Pairwise average nucleotide identity (ANI) was computed for all pairs, then genomes were de-replicated by complete-linkage clustering: 99.99% ANI left 153 genomes (main set), 99.9% left 125 genomes (sensitivity set). One genome was kept per cluster (best assembly level, then fewest scaffolds, then RefSeq before GenBank).
Table_S1_genomes.* lists every accession and shows which genomes were kept or removed and why.
3. Software used
Tool	Version	Used for
skani	0.4.0	pairwise ANI
DefenseFinder	3.0.0 (defense-finder-models 3.1.0)	main defense-system prediction
PADLOC	2.0.0 (PADLOC-DB 2.0.0)	second defense-system prediction (robustness check)
PPanGGOLiN (with panRGP)	2.3.2	pangenome, partitions, RGPs, insertion spots
Pyrodigal	3.7.1 (inside the PPanGGOLiN environment)	gene prediction
geNomad	1.13.0	prophage prediction and mobile-gene annotation
ARAGORN	1.2.41	tRNA genes
FastTree	2.2.0	first core-genome tree
IQ-TREE	3.1.4	maximum-likelihood core-genome tree
R	4.6.2	figures and statistics
RStudio	2026.11.1	interface used to run the R scripts
Python	3.15.2	mapping scripts (standard library only)

R packages the scripts load: ape, dplyr, readr, tidyr, ggplot2, patchwork, ggrepel, vegan, phangorn. Step 28 uses base R graphics only. Check each script's first lines for the exact list.

PPanGGOLiN command used: ppanggolin all --fasta <genome list> --output <folder> --cpu 8 (all other settings at their defaults; the settings can be read from the pangenome file with ppanggolin info --parameters).

4. How to run it

Scripts are numbered in the order they were run. Run each from the project folder. Steps marked Ubuntu were run in Ubuntu (WSL) because the tools are Linux programs; the R steps were run in RStudio.

Some steps were run by hand with the tools and versions in section 3 and are not saved as scripts: downloading the genomes (NCBI Datasets), ANI (skani triangle), de-replication, DefenseFinder, the PPanGGOLiN run, the core-genome alignment, FastTree, ARAGORN, and the merge of the DefenseFinder tables into bp_systems_all.tsv. The PPanGGOLiN command is given in section 3.

Step	Script	What it does	Main inputs	Main outputs
3	fig_step3_defense_overview.R	Defense systems per genome and the 15 most common types (227 genomes)	bp_systems_all.tsv	fig_step3_defense_overview.png
4	fig_step4_ani_overview.R	ANI histogram and genomes kept at each threshold	skani_ani.txt	fig_step4_ani_overview.png
4	fig_step4_ani_heatmap.R	ANI heatmap (optional)	skani_ani.txt	fig_step4_ani_heatmap.png
6	map_defense_to_pangenome.py	Ubuntu. Matches each DefenseFinder gene to a PPanGGOLiN gene by position	bp_ppanggolin_153.list, df_out/, pangenome_153/table/	bp_defense_genes_pangenome.tsv
6	fig_step6_defense_pangenome.R	Persistent, shell and cloud placement of defense genes	bp_defense_genes_pangenome.tsv	fig_step6_defense_pangenome.png
8	fig_step8_core_tree.R	Core tree with defense grid and Mantel test	bp_core_tree.nwk	fig_step8_core_tree_defense.png
9	fig_step9_defense_hotspots.R	Which spots carry defense systems	pangenome_153/summarize_spots.tsv	fig_step9_defense_hotspots.png
10	sens_step10_drop_one_genome.R	Leave-one-genome-out check of steps 8 and 9	as steps 8 and 9	printed in the console
11	fig_step11_rgp_baseline.R	Share of defense genes in RGPs against other genes, by partition	pangenome_153/table/	fig_step11_rgp_baseline.png
12	run_genomad_batch.sh	Ubuntu. geNomad on 31 genomes per batch (bash run_genomad_batch.sh N, N = 1 to 5)	genome FASTA files	geNomad folders
12	fig_step12_prophage_overlap.R	Defense genes inside predicted prophages	geNomad output	fig_step12_prophage_overlap.png
13	fig_step13_metadata.R	Region of each genome; systems per genome by region	bp_metadata_153.tsv	bp_metadata_clean.csv, fig_step13_metadata.png
14	fig_step14_lineage_check.R	Defense systems per genome inside lineages cut from the tree	bp_metadata_clean.csv	bp_lineage_table.csv, fig_step14_lineage_check.png
15	fig_step15_defense_types_lineage.R	Defense types in the lineage holding most South Asian genomes	bp_lineage_table.csv	fig_step15_defense_types_lineage.png
16	fig_step16_srilanka_relatedness.R	Tree distance and ANI between Sri Lankan, Indian and other genomes	bp_lineage_table.csv, skani_ani.txt	fig_step16_srilanka_relatedness.png
17	run_iqtree_core.sh	Ubuntu. IQ-TREE maximum-likelihood core tree (ModelFinder, ascertainment correction, 1000 ultrafast bootstraps)	core_snps.aln	iqtree/bp_core.treefile
18	fig_step18_compare_trees.R	Do steps 8 and 14 hold on the IQ-TREE tree?	both trees	fig_step18_tree_comparison.png
19	fig_step19_iqtree_lineages.R	Steps 14 and 16 repeated on the IQ-TREE tree (k = 7)	iqtree/bp_core.treefile	fig_step19_iqtree_lineages.png, fig_step19_srilanka_iqtree.png
20	fig_step20_sensitivity_125.R	153-genome against 125-genome results	pangenome_125/, bp_defense_genes_pangenome_125.tsv	fig_step20_sensitivity_125.png
21	run_padloc_all.sh	Ubuntu. PADLOC on every genome; safe to stop and restart	genome list	padloc_153/
22	compare_padloc_defensefinder.py	Ubuntu. Systems seen by both tools or one	padloc_153/, bp_defense_genes_pangenome.tsv	padloc_vs_defensefinder_per_genome.tsv and others
23	map_padloc_to_pangenome.py	Ubuntu. Places PADLOC genes in the pangenome	padloc_153/, pangenome_153/table/	bp_padloc_genes_pangenome.tsv, bp_padloc_pangenome_summary.csv
24	fig_step24_padloc_pangenome.R	PADLOC genes by partition and RGP	bp_padloc_pangenome_summary.csv	fig_step24_padloc_pangenome.png
25	fig_step25_rgp_within_partition.R	Defense genes in RGPs against other genes of the same partition, both tools	pangenome_153/table/	fig_step25_rgp_within_partition.png
26	fig_step26_defense_islands.R	Defense-carrying RGPs: prophage evidence, systems per RGP, spots by lineage	pangenome_153/table/	fig_step26_defense_islands.png
27	fig_step27_mobile_genes_in_rgps.R	Integrase, transposase and conjugation genes in RGPs	geNomad gene tables	fig_step27_mobile_genes_in_rgps.png, bp_mobile_terms_found.csv
28	fig_step28_spot_content_base.R	Defense content of the largest spots in each lineage (base R only)	bp_core_tree.nwk, bp_defense_genes_pangenome.tsv	fig_step28_spot_content.png, fig_step28_spot_tree.png
29	step29_spot_flanks_trna.R	Gene families at the two ends of each RGP of the four largest spots; tRNA check	pangenome_153/table/	bp_spot_flanks_by_rgp.csv, bp_spot_border_families.csv
after 29	check_spot28_ends.py	Ubuntu. Looks at the ends of the spot_28 RGPs	bp_spot_flanks_by_rgp.csv	printed output
31	step31_spot_trna_detail.R	Which tRNA gene lies next to the RGPs of spot_1 and spot_29	bp_spot_flanks_by_rgp.csv, bp_trna_aragorn/	bp_spot_trna_detail.csv, bp_spot_trna_nearest.csv
32	step32_lineage_tree_distance.R	Median tree distance between lineages	bp_core_tree.nwk, bp_lineage_table.csv	bp_lineage_tree_distance.csv
33	explain_dms_other.py	Ubuntu. What the persistent PADLOC DMS_other genes are	bp_padloc_genes_pangenome.tsv	bp_dms_other_genes.csv, bp_dms_other_summary.csv

Input and output names follow the header comment of each script. If a script writes a different name, the script is the reference.

5. Key tables
File	Contents
Table_S1_genomes.csv	The 227 accessions with set membership and metadata
bp_defense_genes_pangenome.tsv	One row per defense gene, with pangenome family, partition, RGP and spot
bp_defense_by_spot.csv, bp_defense_by_type_pangenome.csv	Defense systems per spot and per type and partition
bp_spot_flanks_by_rgp.csv, bp_spot_border_families.csv	RGP border genes that define each insertion spot
bp_lineage_table.csv, bp_lineage_tree_distance.csv	Lineage of each genome and distances between lineages
bp_dms_other_genes.csv	PADLOC DMS_other genes
6. How to read the results
Genomes of one species are related and are not independent observations, so the scripts report counts, percentages and medians. They do not report p-values.
A defense gene was matched to a pangenome gene by position (same contig and strand, same 3′ end, otherwise at least 50% overlap). Genes that could not be matched are counted and reported, not guessed.
Region and ancestry could not be separated for South Asian genomes: nearly all belong to one lineage.
A predicted system is a prediction. It does not show that the system works or protects against any phage.
7. Use of AI tools

Claude (Anthropic; used through the claude.ai web app in 2026) was used to help write and debug the scripts, draft and edit text, and check references against PubMed. The author ran all analyses, checked the outputs and is responsible for the content.

8. Licence and citation
Licence: MIT, for the code and the tables (see the file LICENSE).
How to cite: Ayon MMH. bp-defense-atlas: code and tables for an anti-phage defense system atlas of 153 Burkholderia pseudomallei genomes (version 1.0.0). GitHub, 2026. https://github.com/maayon2000-maker/bp-defense-atlas. The Zenodo DOI (see Archive above) and the paper will be added here when they exist.
