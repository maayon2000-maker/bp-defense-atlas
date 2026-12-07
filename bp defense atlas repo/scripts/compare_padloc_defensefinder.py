#!/usr/bin/env python3
"""
compare_padloc_defensefinder.py

Compares the two defense-system finders on the same 153 genomes:
  DefenseFinder  -> bp_defense_genes_pangenome.tsv   (made earlier by map_defense_to_pangenome.py)
  PADLOC         -> padloc_153/<genome>/<genome>_padloc.csv

The two programs name their genes and systems differently, so genes are matched by POSITION:
a DefenseFinder gene and a PADLOC gene are "the same gene" when they are on the same genome,
the same contig and the same strand, and overlap by at least 50% of the shorter gene.

Two definitions are used for a system found by one finder and "seen" by the other:
  shared_any       = at least 1 of its genes overlaps a gene of a system from the other finder
  shared_majority  = at least half of its genes overlap genes of systems from the other finder

This is a descriptive comparison. It does not say which finder is right: a system found by only
one finder can be a missed detection by the other, or a false detection by the first.

Run from the project folder:   python3 compare_padloc_defensefinder.py
Needs only Python 3 (no extra packages).

Inputs : bp_defense_genes_pangenome.tsv, padloc_153/*/*_padloc.csv
Outputs: padloc_vs_defensefinder_per_genome.tsv    one row per genome (counts of systems)
         padloc_vs_defensefinder_systems.tsv       one row per system of either finder
         padloc_vs_defensefinder_gene_pairs.tsv    one row per overlapping gene pair
         padloc_vs_defensefinder_type_pairs.tsv    which DefenseFinder type meets which PADLOC system
"""
import csv
import glob
import os
import re
import sys
from collections import defaultdict, Counter

DF_FILE = "bp_defense_genes_pangenome.tsv"
PADLOC_DIR = "padloc_153"
MIN_OVERLAP_FRACTION = 0.5
ACC = re.compile(r"(GC[AF]_\d+\.\d+)")

if not os.path.isfile(DF_FILE):
    sys.exit("Not found: %s   (are you in the project folder?)" % DF_FILE)

# ---------------------------------------------------------------- DefenseFinder genes
df_genes = []          # one dict per distinct gene of a system
seen = set()
with open(DF_FILE, newline="") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        key = (r["genome"], r["sys_id"], r["df_gene"])
        if key in seen:            # identical repeated rows are counted once
            continue
        seen.add(key)
        a, b = int(r["start"]), int(r["end"])
        df_genes.append({"genome": r["genome"], "sys": r["sys_id"], "type": r["type"],
                         "subtype": r["subtype"], "gene": r["df_gene"], "contig": r["contig"],
                         "start": min(a, b), "end": max(a, b), "strand": r["strand"]})

# ---------------------------------------------------------------- PADLOC genes
pl_genes = []
pl_files = sorted(glob.glob(os.path.join(PADLOC_DIR, "*", "*_padloc.csv")))
if not pl_files:
    sys.exit("No PADLOC result files found in %s/*/*_padloc.csv" % PADLOC_DIR)
pl_genomes = set()
for path in pl_files:
    m = ACC.match(os.path.basename(path))
    if not m:
        sys.exit("Cannot read a genome accession from the file name: %s" % path)
    genome = m.group(1)
    pl_genomes.add(genome)
    with open(path, newline="") as fh:
        for r in csv.DictReader(fh):
            a, b = int(r["start"]), int(r["end"])
            pl_genes.append({"genome": genome, "sys": genome + "|" + r["system.number"],
                             "type": r["system"], "gene": r["target.name"], "contig": r["seqid"],
                             "start": min(a, b), "end": max(a, b), "strand": r["strand"]})

df_genomes = set(g["genome"] for g in df_genes)
print("DefenseFinder genomes with systems:", len(df_genomes))
print("PADLOC result files (genomes)     :", len(pl_genomes))
if df_genomes - pl_genomes:
    print("  in DefenseFinder but no PADLOC file:", sorted(df_genomes - pl_genomes)[:5])
all_genomes = sorted(df_genomes | pl_genomes)

# ---------------------------------------------------------------- match genes by position
by_group = defaultdict(list)
for g in pl_genes:
    by_group[(g["genome"], g["contig"], g["strand"])].append(g)

pairs = []             # (df gene, padloc gene, overlap fraction)
for d in df_genes:
    for p in by_group.get((d["genome"], d["contig"], d["strand"]), []):
        ov = min(d["end"], p["end"]) - max(d["start"], p["start"]) + 1
        if ov <= 0:
            continue
        frac = ov / min(d["end"] - d["start"] + 1, p["end"] - p["start"] + 1)
        if frac >= MIN_OVERLAP_FRACTION:
            pairs.append((d, p, frac))

# ---------------------------------------------------------------- systems of each finder
def collect(genes):
    systems = {}
    for g in genes:
        s = systems.setdefault((g["genome"], g["sys"]), {"genome": g["genome"], "sys": g["sys"],
                               "type": g["type"], "genes": set()})
        s["genes"].add(g["gene"])
    return systems

df_sys = collect(df_genes)
pl_sys = collect(pl_genes)

df_hit = defaultdict(set)      # (genome, sys) -> its genes that overlap a PADLOC gene
df_partner = defaultdict(set)  # (genome, sys) -> PADLOC system names met
pl_hit = defaultdict(set)
pl_partner = defaultdict(set)
sys_pairs = set()
for d, p, f in pairs:
    kd, kp = (d["genome"], d["sys"]), (p["genome"], p["sys"])
    df_hit[kd].add(d["gene"]); df_partner[kd].add(p["type"])
    pl_hit[kp].add(p["gene"]); pl_partner[kp].add(d["type"])
    sys_pairs.add((kd, kp))

def status(n_hit, n_genes):
    if n_hit == 0:
        return "only_this_finder"
    return "shared_majority" if n_hit * 2 >= n_genes else "shared_minority"

rows = []
for k, s in sorted(df_sys.items()):
    n, h = len(s["genes"]), len(df_hit[k])
    rows.append(["DefenseFinder", s["genome"], s["sys"], s["type"], n, h, status(h, n),
                 ";".join(sorted(df_partner[k]))])
for k, s in sorted(pl_sys.items()):
    n, h = len(s["genes"]), len(pl_hit[k])
    rows.append(["PADLOC", s["genome"], s["sys"].split("|")[1], s["type"], n, h, status(h, n),
                 ";".join(sorted(pl_partner[k]))])

with open("padloc_vs_defensefinder_systems.tsv", "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t")
    w.writerow(["finder", "genome", "system_id_or_number", "system_name", "n_genes",
                "n_genes_overlapping_other_finder", "status", "systems_met_in_other_finder"])
    w.writerows(rows)

with open("padloc_vs_defensefinder_gene_pairs.tsv", "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t")
    w.writerow(["genome", "contig", "strand", "df_system", "df_type", "df_gene",
                "padloc_system_number", "padloc_system", "padloc_gene", "overlap_fraction"])
    for d, p, f in pairs:
        w.writerow([d["genome"], d["contig"], d["strand"], d["sys"], d["type"], d["gene"],
                    p["sys"].split("|")[1], p["type"], p["gene"], round(f, 3)])

tp = Counter((df_sys[a]["type"], pl_sys[b]["type"]) for a, b in sys_pairs)
with open("padloc_vs_defensefinder_type_pairs.tsv", "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t")
    w.writerow(["defensefinder_type", "padloc_system", "n_system_pairs_sharing_a_gene"])
    for (a, b), n in sorted(tp.items(), key=lambda x: (-x[1], x[0])):
        w.writerow([a, b, n])

# ---------------------------------------------------------------- per genome
per = []
for g in all_genomes:
    d_keys = [k for k in df_sys if k[0] == g]
    p_keys = [k for k in pl_sys if k[0] == g]
    d_any = sum(1 for k in d_keys if df_hit[k])
    p_any = sum(1 for k in p_keys if pl_hit[k])
    per.append([g, len(d_keys), len(p_keys), d_any, p_any,
                len(d_keys) - d_any, len(p_keys) - p_any])
with open("padloc_vs_defensefinder_per_genome.tsv", "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t")
    w.writerow(["genome", "defensefinder_systems", "padloc_systems",
                "defensefinder_systems_shared_any", "padloc_systems_shared_any",
                "defensefinder_only", "padloc_only"])
    w.writerows(per)

# ---------------------------------------------------------------- console summary
nd, npl = len(df_sys), len(pl_sys)
d_any = sum(1 for k in df_sys if df_hit[k])
p_any = sum(1 for k in pl_sys if pl_hit[k])
d_maj = sum(1 for k in df_sys if len(df_hit[k]) * 2 >= len(df_sys[k]["genes"]) and df_hit[k])
p_maj = sum(1 for k in pl_sys if len(pl_hit[k]) * 2 >= len(pl_sys[k]["genes"]) and pl_hit[k])
print()
print("DefenseFinder systems: %d   PADLOC systems: %d" % (nd, npl))
print("overlapping gene pairs: %d" % len(pairs))
print("DefenseFinder systems seen by PADLOC : any gene %d (%.1f%%), half or more of genes %d (%.1f%%)"
      % (d_any, 100.0 * d_any / nd, d_maj, 100.0 * d_maj / nd))
print("PADLOC systems seen by DefenseFinder : any gene %d (%.1f%%), half or more of genes %d (%.1f%%)"
      % (p_any, 100.0 * p_any / npl, p_maj, 100.0 * p_maj / npl))
print("systems per genome, median: DefenseFinder %s, PADLOC %s"
      % (sorted(r[1] for r in per)[len(per) // 2], sorted(r[2] for r in per)[len(per) // 2]))
print()
print("DefenseFinder-only systems, by type (top 10):")
for t, n in Counter(s["type"] for k, s in df_sys.items() if not df_hit[k]).most_common(10):
    print("  %-28s %d" % (t, n))
print("PADLOC-only systems, by name (top 10):")
for t, n in Counter(s["type"] for k, s in pl_sys.items() if not pl_hit[k]).most_common(10):
    print("  %-28s %d" % (t, n))
print()
print("Written: padloc_vs_defensefinder_per_genome.tsv, _systems.tsv, _gene_pairs.tsv, _type_pairs.tsv")
