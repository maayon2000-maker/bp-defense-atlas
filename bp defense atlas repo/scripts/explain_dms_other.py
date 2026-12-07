#!/usr/bin/env python3
"""
explain_dms_other.py   (script 33)

Question: the 66 PERSISTENT genes called "DMS_other" by PADLOC all lie inside a region of genome
plasticity (RGP). What are these genes? PADLOC's DMS_other is a loose model that captures various
DNA-modification system proteins, so it may be catching generic genes (for example DNA
methyltransferases) and not defense systems. This script only LISTS what is there. It tests nothing
and gives no p-values (the genomes are related, so they are not independent observations).

It does three things:
  1. takes the DMS_other rows of bp_padloc_genes_pangenome.tsv (made by map_padloc_to_pangenome.py);
  2. for each one, looks up PADLOC's own columns for that gene (which profile hit it, and the protein
     description) in padloc_153/*/<accession>*_padloc.csv;
  3. counts by partition, by gene family, by profile and by description, and by spot.

Run from the project folder:   python3 explain_dms_other.py
Needs only Python 3 (no extra packages).

Inputs : bp_padloc_genes_pangenome.tsv, bp_ppanggolin_153.list is NOT needed,
         padloc_153/*/<accession>*_padloc.csv
Outputs: bp_dms_other_genes.csv          (one row per DMS_other gene, all partitions)
         bp_dms_other_summary.csv        (counts, long format: table, value, n_genes, n_genomes)
Also prints the summary on the screen.
"""
import csv
import glob
import os
import sys
from collections import Counter, defaultdict

IN_FILE = "bp_padloc_genes_pangenome.tsv"
PADLOC_DIR = sys.argv[1] if len(sys.argv) > 1 else "padloc_153"

if not os.path.isfile(IN_FILE):
    sys.exit("Not found: %s   (are you in the project folder?)" % IN_FILE)

# ---- 1. the DMS_other rows
rows = []
with open(IN_FILE, newline="") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        if r["group"] == "DMS_other":
            rows.append(r)
print("DMS_other gene rows: %d" % len(rows))
by_part = Counter(r["partition"] or "unmatched" for r in rows)
print("by partition:", dict(by_part))

# ---- 2. PADLOC's own columns, per genome
wanted_cols = ["hmm.accession", "hmm.name", "protein.name", "target.description", "full_seq.E.value",
               "target.coverage", "hmm.coverage"]
padloc_info = {}          # (genome, system.number, target.name) -> dict of the wanted columns
header_printed = False
for acc in sorted(set(r["genome"] for r in rows)):
    files = sorted(glob.glob(os.path.join(PADLOC_DIR, "*", acc + "*_padloc.csv")))
    if not files:
        print("  no PADLOC file for", acc)
        continue
    with open(files[0], newline="") as fh:
        rd = csv.DictReader(fh)
        if not header_printed:
            print("PADLOC csv columns found:", rd.fieldnames)
            header_printed = True
        for p in rd:
            if p["system"] != "DMS_other":
                continue
            key = (acc, p["system.number"], p["target.name"])
            padloc_info.setdefault(key, {c: p.get(c, "") for c in wanted_cols})

# ---- 3. write the gene table
out_cols = ["genome", "system_number", "padloc_gene", "partition", "family", "RGP", "Spot",
            "nb_copy_in_genome", "df_status"] + wanted_cols
n_missing = 0
with open("bp_dms_other_genes.csv", "w", newline="") as fo:
    w = csv.writer(fo)
    w.writerow(out_cols)
    for r in rows:
        info = padloc_info.get((r["genome"], r["system_number"], r["padloc_gene"]))
        if info is None:
            n_missing += 1
            info = {c: "" for c in wanted_cols}
        r.update(info)
        w.writerow([r["genome"], r["system_number"], r["padloc_gene"], r["partition"], r["family"],
                    r["RGP"], r["Spot"], r["nb_copy_in_genome"], r["df_status"]] + [info[c] for c in wanted_cols])
print("rows with no PADLOC line found: %d" % n_missing)


# ---- 4. counts
def tally(subset, field):
    n_genes, genomes = Counter(), defaultdict(set)
    for r in subset:
        v = r.get(field, "") or "(empty)"
        n_genes[v] += 1
        genomes[v].add(r["genome"])
    return [(v, n, len(genomes[v])) for v, n in n_genes.most_common()]


persistent = [r for r in rows if r["partition"] == "persistent"]
sets = [("all DMS_other genes", rows), ("persistent DMS_other genes", persistent)]
with open("bp_dms_other_summary.csv", "w", newline="") as fo:
    w = csv.writer(fo)
    w.writerow(["gene_set", "field", "value", "n_genes", "n_genomes"])
    for label, subset in sets:
        print("\n==== %s (n = %d) ====" % (label, len(subset)))
        n_in_rgp = sum(1 for r in subset if r["RGP"] not in ("", "-", "0"))
        print("with an RGP name: %d" % n_in_rgp)
        for field in ["partition", "family", "hmm.name", "hmm.accession", "target.description", "protein.name",
                      "Spot", "df_status"]:
            t = tally(subset, field)
            for v, n, g in t:
                w.writerow([label, field, v, n, g])
            print("-- %s: %d different values; top 8:" % (field, len(t)))
            for v, n, g in t[:8]:
                print("   %-60s genes %3d  genomes %3d" % (str(v)[:60], n, g))

print("\nWrote bp_dms_other_genes.csv and bp_dms_other_summary.csv")
