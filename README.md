# Anti-phage defense systems in *Burkholderia pseudomallei*: code for the genome atlas

Code and tables for a descriptive study of how anti-phage defense systems are carried in 153 public *B. pseudomallei* genomes (de-replicated from 227): how many lie in regions of genomic plasticity (RGPs), whether a few insertion spots hold most of them, and what evidence there is for mobile elements.

All results are computational predictions. Nothing here was tested in the laboratory.

* **Manuscript:** in preparation
* **Archive (Zenodo DOI): https://doi.org/10.5281/zenodo.24947726
* **Author:** Mohammad Motahar Hossain Ayon, BRAC University, Dhaka, Bangladesh

\---

## 1\. What is in this repository

All files sit together in the main folder of this repository:

* the 32 scripts (`.R`, `.py`, `.sh`), one per analysis step, named as in section 4
* `Table\\\_S1\\\_genomes.csv` and `Table\\\_S1\\\_genomes.xlsx`: all 227 accessions; the 153-genome main set and the 125-genome sensitivity set are marked; BioSample details of the 153
* the small result tables written by the scripts (`.csv`, listed in section 5)

Large intermediate files (genome FASTA files, PPanGGOLiN, PADLOC and geNomad output folders, the IQ-TREE run) are not stored here. They can be remade with the commands in section 4.

## 2\. The data

* 227 public *B. pseudomallei* assemblies from the NCBI Datasets genome website (taxon ID 28450), downloaded on 4 December 2026. Filters: annotated genomes; atypical genomes excluded; genomes from large multi-isolate projects excluded; assembly level chromosome or complete.
* Pairwise average nucleotide identity (ANI) was computed for all pairs, then genomes were de-replicated by complete-linkage clustering: 99.99% ANI left 153 genomes (main set), 99.9% left 125 genomes (sensitivity set). One genome was kept per cluster (best assembly level, then fewest scaffolds, then RefSeq before GenBank).
* `Table\\\_S1\\\_genomes.\\\*` lists every accession and shows which genomes were kept or removed and why.

## 3\. Software used

|Tool|Version|Used for|
|-|-|-|
|skani|0.4.0|pairwise ANI|
|DefenseFinder|3.0.0 (defense-finder-models 3.1.0)|main defense-system prediction|
|PADLOC|2.0.0 (PADLOC-DB 2.0.0)|second defense-system prediction (robustness check)|
|PPanGGOLiN (with panRGP)|2.3.2|pangenome, partitions, RGPs, insertion spots|
|Pyrodigal|3.7.1 (inside the PPanGGOLiN environment)|gene prediction|
|geNomad|1.13.0|prophage prediction and mobile-gene annotation|
|ARAGORN|1.2.41|tRNA genes|
|FastTree|2.2.0|first core-genome tree|
|IQ-TREE|3.1.4|maximum-likelihood core-genome tree|
|R|4.6.2|figures and statistics|
|RStudio|2026.11.1|interface used to run the R scripts|
|Python|3.15.2|mapping scripts (standard library only)|

R packages the scripts load: ape, dplyr, readr, tidyr, ggplot2, patchwork, ggrepel, vegan, phangorn. Step 28 uses base R graphics only. Check each script's first lines for the exact list.

PPanGGOLiN command used: `ppanggolin all --fasta <genome list> --output <folder> --cpu 8` (all other settings at their defaults; the settings can be read from the pangenome file with `ppanggolin info --parameters`).

## 4\. How to run it

Scripts are numbered in the order they were run. Run each from the project folder. Steps marked **Ubuntu** were run in Ubuntu (WSL) because the tools are Linux programs; the R steps were run in RStudio.

Some steps were run by hand with the tools and versions in section 3 and are not saved as scripts: downloading the genomes (NCBI Datasets), ANI (`skani triangle`), de-replication, DefenseFinder, the PPanGGOLiN run, the core-genome alignment, FastTree, ARAGORN, and the merge of the DefenseFinder tables into `bp\\\_systems\\\_all.tsv`. The PPanGGOLiN command is given in section 3.

|Step|Script|What it does|Main inputs|Main outputs|
|-|-|-|-|-|
|3|`fig\\\_step3\\\_defense\\\_overview.R`|Defense systems per genome and the 15 most common types (227 genomes)|`bp\\\_systems\\\_all.tsv`|`fig\\\_step3\\\_defense\\\_overview.png`|
|4|`fig\\\_step4\\\_ani\\\_overview.R`|ANI histogram and genomes kept at each threshold|`skani\\\_ani.txt`|`fig\\\_step4\\\_ani\\\_overview.png`|
|4|`fig\\\_step4\\\_ani\\\_heatmap.R`|ANI heatmap (optional)|`skani\\\_ani.txt`|`fig\\\_step4\\\_ani\\\_heatmap.png`|
|6|`map\\\_defense\\\_to\\\_pangenome.py`|**Ubuntu.** Matches each DefenseFinder gene to a PPanGGOLiN gene by position|`bp\\\_ppanggolin\\\_153.list`, `df\\\_out/`, `pangenome\\\_153/table/`|`bp\\\_defense\\\_genes\\\_pangenome.tsv`|
|6|`fig\\\_step6\\\_defense\\\_pangenome.R`|Persistent, shell and cloud placement of defense genes|`bp\\\_defense\\\_genes\\\_pangenome.tsv`|`fig\\\_step6\\\_defense\\\_pangenome.png`|
|8|`fig\\\_step8\\\_core\\\_tree.R`|Core tree with defense grid and Mantel test|`bp\\\_core\\\_tree.nwk`|`fig\\\_step8\\\_core\\\_tree\\\_defense.png`|
|9|`fig\\\_step9\\\_defense\\\_hotspots.R`|Which spots carry defense systems|`pangenome\\\_153/summarize\\\_spots.tsv`|`fig\\\_step9\\\_defense\\\_hotspots.png`|
|10|`sens\\\_step10\\\_drop\\\_one\\\_genome.R`|Leave-one-genome-out check of steps 8 and 9|as steps 8 and 9|printed in the console|
|11|`fig\\\_step11\\\_rgp\\\_baseline.R`|Share of defense genes in RGPs against other genes, by partition|`pangenome\\\_153/table/`|`fig\\\_step11\\\_rgp\\\_baseline.png`|
|12|`run\\\_genomad\\\_batch.sh`|**Ubuntu.** geNomad on 31 genomes per batch (`bash run\\\_genomad\\\_batch.sh N`, N = 1 to 5)|genome FASTA files|geNomad folders|
|12|`fig\\\_step12\\\_prophage\\\_overlap.R`|Defense genes inside predicted prophages|geNomad output|`fig\\\_step12\\\_prophage\\\_overlap.png`|
|13|`fig\\\_step13\\\_metadata.R`|Region of each genome; systems per genome by region|`bp\\\_metadata\\\_153.tsv`|`bp\\\_metadata\\\_clean.csv`, `fig\\\_step13\\\_metadata.png`|
|14|`fig\\\_step14\\\_lineage\\\_check.R`|Defense systems per genome inside lineages cut from the tree|`bp\\\_metadata\\\_clean.csv`|`bp\\\_lineage\\\_table.csv`, `fig\\\_step14\\\_lineage\\\_check.png`|
|15|`fig\\\_step15\\\_defense\\\_types\\\_lineage.R`|Defense types in the lineage holding most South Asian genomes|`bp\\\_lineage\\\_table.csv`|`fig\\\_step15\\\_defense\\\_types\\\_lineage.png`|
|16|`fig\\\_step16\\\_srilanka\\\_relatedness.R`|Tree distance and ANI between Sri Lankan, Indian and other genomes|`bp\\\_lineage\\\_table.csv`, `skani\\\_ani.txt`|`fig\\\_step16\\\_srilanka\\\_relatedness.png`|
|17|`run\\\_iqtree\\\_core.sh`|**Ubuntu.** IQ-TREE maximum-likelihood core tree (ModelFinder, ascertainment correction, 1000 ultrafast bootstraps)|`core\\\_snps.aln`|`iqtree/bp\\\_core.treefile`|
|18|`fig\\\_step18\\\_compare\\\_trees.R`|Do steps 8 and 14 hold on the IQ-TREE tree?|both trees|`fig\\\_step18\\\_tree\\\_comparison.png`|
|19|`fig\\\_step19\\\_iqtree\\\_lineages.R`|Steps 14 and 16 repeated on the IQ-TREE tree (k = 7)|`iqtree/bp\\\_core.treefile`|`fig\\\_step19\\\_iqtree\\\_lineages.png`, `fig\\\_step19\\\_srilanka\\\_iqtree.png`|
|20|`fig\\\_step20\\\_sensitivity\\\_125.R`|153-genome against 125-genome results|`pangenome\\\_125/`, `bp\\\_defense\\\_genes\\\_pangenome\\\_125.tsv`|`fig\\\_step20\\\_sensitivity\\\_125.png`|
|21|`run\\\_padloc\\\_all.sh`|**Ubuntu.** PADLOC on every genome; safe to stop and restart|genome list|`padloc\\\_153/`|
|22|`compare\\\_padloc\\\_defensefinder.py`|**Ubuntu.** Systems seen by both tools or one|`padloc\\\_153/`, `bp\\\_defense\\\_genes\\\_pangenome.tsv`|`padloc\\\_vs\\\_defensefinder\\\_per\\\_genome.tsv` and others|
|23|`map\\\_padloc\\\_to\\\_pangenome.py`|**Ubuntu.** Places PADLOC genes in the pangenome|`padloc\\\_153/`, `pangenome\\\_153/table/`|`bp\\\_padloc\\\_genes\\\_pangenome.tsv`, `bp\\\_padloc\\\_pangenome\\\_summary.csv`|
|24|`fig\\\_step24\\\_padloc\\\_pangenome.R`|PADLOC genes by partition and RGP|`bp\\\_padloc\\\_pangenome\\\_summary.csv`|`fig\\\_step24\\\_padloc\\\_pangenome.png`|
|25|`fig\\\_step25\\\_rgp\\\_within\\\_partition.R`|Defense genes in RGPs against other genes of the same partition, both tools|`pangenome\\\_153/table/`|`fig\\\_step25\\\_rgp\\\_within\\\_partition.png`|
|26|`fig\\\_step26\\\_defense\\\_islands.R`|Defense-carrying RGPs: prophage evidence, systems per RGP, spots by lineage|`pangenome\\\_153/table/`|`fig\\\_step26\\\_defense\\\_islands.png`|
|27|`fig\\\_step27\\\_mobile\\\_genes\\\_in\\\_rgps.R`|Integrase, transposase and conjugation genes in RGPs|geNomad gene tables|`fig\\\_step27\\\_mobile\\\_genes\\\_in\\\_rgps.png`, `bp\\\_mobile\\\_terms\\\_found.csv`|
|28|`fig\\\_step28\\\_spot\\\_content\\\_base.R`|Defense content of the largest spots in each lineage (base R only)|`bp\\\_core\\\_tree.nwk`, `bp\\\_defense\\\_genes\\\_pangenome.tsv`|`fig\\\_step28\\\_spot\\\_content.png`, `fig\\\_step28\\\_spot\\\_tree.png`|
|29|`step29\\\_spot\\\_flanks\\\_trna.R`|Gene families at the two ends of each RGP of the four largest spots; tRNA check|`pangenome\\\_153/table/`|`bp\\\_spot\\\_flanks\\\_by\\\_rgp.csv`, `bp\\\_spot\\\_border\\\_families.csv`|
|after 29|`check\\\_spot28\\\_ends.py`|**Ubuntu.** Looks at the ends of the spot\_28 RGPs|`bp\\\_spot\\\_flanks\\\_by\\\_rgp.csv`|printed output|
|31|`step31\\\_spot\\\_trna\\\_detail.R`|Which tRNA gene lies next to the RGPs of spot\_1 and spot\_29|`bp\\\_spot\\\_flanks\\\_by\\\_rgp.csv`, `bp\\\_trna\\\_aragorn/`|`bp\\\_spot\\\_trna\\\_detail.csv`, `bp\\\_spot\\\_trna\\\_nearest.csv`|
|32|`step32\\\_lineage\\\_tree\\\_distance.R`|Median tree distance between lineages|`bp\\\_core\\\_tree.nwk`, `bp\\\_lineage\\\_table.csv`|`bp\\\_lineage\\\_tree\\\_distance.csv`|
|33|`explain\\\_dms\\\_other.py`|**Ubuntu.** What the persistent PADLOC DMS\_other genes are|`bp\\\_padloc\\\_genes\\\_pangenome.tsv`|`bp\\\_dms\\\_other\\\_genes.csv`, `bp\\\_dms\\\_other\\\_summary.csv`|

Input and output names follow the header comment of each script. If a script writes a different name, the script is the reference.

## 5\. Key tables

|File|Contents|
|-|-|
|`Table\\\_S1\\\_genomes.csv`|The 227 accessions with set membership and metadata|
|`bp\\\_defense\\\_genes\\\_pangenome.tsv`|One row per defense gene, with pangenome family, partition, RGP and spot|
|`bp\\\_defense\\\_by\\\_spot.csv`, `bp\\\_defense\\\_by\\\_type\\\_pangenome.csv`|Defense systems per spot and per type and partition|
|`bp\\\_spot\\\_flanks\\\_by\\\_rgp.csv`, `bp\\\_spot\\\_border\\\_families.csv`|RGP border genes that define each insertion spot|
|`bp\\\_lineage\\\_table.csv`, `bp\\\_lineage\\\_tree\\\_distance.csv`|Lineage of each genome and distances between lineages|
|`bp\\\_dms\\\_other\\\_genes.csv`|PADLOC DMS\_other genes|

## 6\. How to read the results

* Genomes of one species are related and are not independent observations, so the scripts report counts, percentages and medians. They do not report p-values.
* A defense gene was matched to a pangenome gene by position (same contig and strand, same 3′ end, otherwise at least 50% overlap). Genes that could not be matched are counted and reported, not guessed.
* Region and ancestry could not be separated for South Asian genomes: nearly all belong to one lineage.
* A predicted system is a prediction. It does not show that the system works or protects against any phage.

## 7\. Use of AI tools

Claude (Anthropic; used through the claude.ai web app in 2026) was used to format and edit text to make it readable. The first author ran all the analyses, checked the outputs and is responsible for the content.

## 8\. Licence and citation

* **Licence:** MIT, for the code and the tables (see the file `LICENSE`).
* **How to cite:** Ayon MMH. *bp-pseudomallei-defense-atlas: code and tables for an anti-phage defense system atlas of 153 Burkholderia pseudomallei genomes* (version 1.0.0). GitHub, 2026. https://github.com/maayon2000-maker/bp-pseudomallei-defense-atlas. The Zenodo DOI (see Archive above) and the paper will be added here when they exist.

