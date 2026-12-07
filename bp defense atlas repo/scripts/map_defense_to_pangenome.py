#!/usr/bin/env python3
"""
map_defense_to_pangenome.py

For every defense system that DefenseFinder found in the 153 genomes of the pangenome,
find the matching gene in the PPanGGOLiN table and copy its partition / RGP / spot / module.

Matching is done by POSITION (same contig, same strand), because the two programs
numbered their genes independently:
  1. "exact_3prime": the gene's 3' end (the end where translation stops) is at the same coordinate.
  2. "overlap": otherwise, the PPanGGOLiN gene that overlaps the defense gene by at least
     50% of the shorter gene. If several do, the one with the largest overlap is taken.
  3. "none": no PPanGGOLiN gene found (reported, never guessed).

Run from the project folder:   python3 map_defense_to_pangenome.py
(125-genome run: python3 map_defense_to_pangenome.py bp_ppanggolin_125.list pangenome_125 bp_defense_genes_pangenome_125.tsv bp_defense_systems_pangenome_125.tsv)
Needs only Python 3 (no extra packages).

Inputs : bp_ppanggolin_153.list, df_out/<genome>/..., pangenome_153/table/<accession>.tsv
Outputs: bp_defense_genes_pangenome.tsv    (one row per defense gene)
         bp_defense_systems_pangenome.tsv  (one row per defense system)
"""
import csv
import os
import sys
from collections import defaultdict, Counter

# Optional arguments (for the 125-genome sensitivity run):
#   python3 map_defense_to_pangenome.py LIST PANGENOME_DIR OUT_GENES OUT_SYSTEMS
# With no arguments the original 153-genome names are used.
args = sys.argv[1:]
LIST_FILE = args[0] if len(args) > 0 else "bp_ppanggolin_153.list"
PAN_DIR = args[1] if len(args) > 1 else "pangenome_153"
OUT_GENES = args[2] if len(args) > 2 else "bp_defense_genes_pangenome.tsv"
OUT_SYSTEMS = args[3] if len(args) > 3 else "bp_defense_systems_pangenome.tsv"
DF_DIR = "df_out"
PAN_TABLE_DIR = os.path.join(PAN_DIR, "table")
MIN_OVERLAP_FRACTION = 0.5


def read_prt_coordinates(prt_path):
    """Prodigal headers look like: >CP145516.1_435 # 502974 # 506144 # -1 # ID=..."""
    coords = {}
    with open(prt_path) as fh:
        for line in fh:
            if not line.startswith(">"):
                continue
            parts = [p.strip() for p in line[1:].rstrip("\n").split(" # ")]
            gene_id = parts[0].split()[0]
            start, end, strand = int(parts[1]), int(parts[2]), int(parts[3])
            contig = gene_id.rsplit("_", 1)[0]
            coords[gene_id] = (contig, start, end, "+" if strand == 1 else "-")
    return coords


def read_pangenome_table(path):
    by_contig = defaultdict(list)
    with open(path, newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            start, stop = int(row["start"]), int(row["stop"])
            by_contig[row["contig"]].append((min(start, stop), max(start, stop), row["strand"], row))
    return by_contig


def three_prime(start, end, strand):
    return end if strand == "+" else start


def match_gene(contig, start, end, strand, by_contig):
    best = None
    best_ov = 0
    length = end - start + 1
    for (s, e, st, row) in by_contig.get(contig, []):
        if st != strand:
            continue
        if three_prime(s, e, st) == three_prime(start, end, strand):
            return row, "exact_3prime"
        ov = min(end, e) - max(start, s) + 1
        if ov <= 0:
            continue
        shorter = min(length, e - s + 1)
        if ov / shorter >= MIN_OVERLAP_FRACTION and ov > best_ov:
            best, best_ov = row, ov
    if best is not None:
        return best, "overlap"
    return None, "none"


def main():
    if not os.path.exists(LIST_FILE):
        sys.exit("Cannot find " + LIST_FILE + ". Run this script from the project folder.")

    genome_rows = []
    with open(LIST_FILE) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if not line:
                continue
            acc, fna = line.split("\t")[:2]
            stem = os.path.basename(fna)
            if stem.endswith(".fna"):
                stem = stem[:-4]
            genome_rows.append((acc, stem))

    gene_fields = ["genome", "sys_id", "type", "subtype", "df_gene", "contig", "start", "end", "strand",
                   "match_method", "pp_gene", "family", "partition", "nb_copy_in_genome", "RGP", "Spot", "Module"]
    sys_fields = ["genome", "sys_id", "type", "subtype", "n_genes", "n_matched", "partitions",
                  "RGP_values", "Spot_values", "Module_values"]

    method_counts = Counter()
    n_systems = 0
    problems = []

    with open(OUT_GENES, "w", newline="") as fg, open(OUT_SYSTEMS, "w", newline="") as fs:
        wg = csv.writer(fg, delimiter="\t")
        ws = csv.writer(fs, delimiter="\t")
        wg.writerow(gene_fields)
        ws.writerow(sys_fields)

        for acc, stem in genome_rows:
            prt = os.path.join(DF_DIR, stem, stem + ".prt")
            sysf = os.path.join(DF_DIR, stem, stem + "_defense_finder_systems.tsv")
            tab = os.path.join(PAN_TABLE_DIR, acc + ".tsv")
            missing = [p for p in (prt, sysf, tab) if not os.path.exists(p)]
            if missing:
                problems.append((acc, "missing file(s): " + ", ".join(missing)))
                continue

            coords = read_prt_coordinates(prt)
            by_contig = read_pangenome_table(tab)

            with open(sysf, newline="") as fh:
                for srow in csv.DictReader(fh, delimiter="\t"):
                    n_systems += 1
                    genes = [g for g in srow["protein_in_syst"].split(",") if g]
                    parts, rgps, spots, mods = [], [], [], []
                    n_matched = 0
                    for g in genes:
                        if g not in coords:
                            problems.append((acc, "gene " + g + " not found in .prt"))
                            method_counts["gene_not_in_prt"] += 1
                            continue
                        contig, start, end, strand = coords[g]
                        row, how = match_gene(contig, start, end, strand, by_contig)
                        method_counts[how] += 1
                        if row is None:
                            wg.writerow([acc, srow["sys_id"], srow["type"], srow["subtype"], g, contig,
                                         start, end, strand, how, "", "", "", "", "", "", ""])
                            continue
                        n_matched += 1
                        parts.append(row["partition"])
                        rgps.append(row["RGP"])
                        spots.append(row["Spot"])
                        mods.append(row["Module"])
                        wg.writerow([acc, srow["sys_id"], srow["type"], srow["subtype"], g, contig,
                                     start, end, strand, how, row["gene"], row["family"], row["partition"],
                                     row["nb_copy_in_genome"], row["RGP"], row["Spot"], row["Module"]])
                    ws.writerow([acc, srow["sys_id"], srow["type"], srow["subtype"], len(genes), n_matched,
                                 "|".join(sorted(set(parts))), "|".join(sorted(set(rgps))),
                                 "|".join(sorted(set(spots))), "|".join(sorted(set(mods)))])

    print("genomes in list:", len(genome_rows))
    print("systems read:", n_systems)
    print("defense genes by match method:", dict(method_counts))
    print("problems:", len(problems))
    for p in problems[:15]:
        print("  ", p)
    print("wrote", OUT_GENES, "and", OUT_SYSTEMS)


if __name__ == "__main__":
    main()
