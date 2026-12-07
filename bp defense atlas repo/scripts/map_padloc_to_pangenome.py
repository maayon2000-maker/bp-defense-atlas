#!/usr/bin/env python3
"""
map_padloc_to_pangenome.py

Puts every PADLOC gene into the PPanGGOLiN pangenome, the same way map_defense_to_pangenome.py
did for DefenseFinder genes, and then asks: do the pangenome numbers (persistent / shell / cloud,
inside an RGP, inside a spot) look the same for PADLOC's genes as for DefenseFinder's genes?

Matching is by POSITION (same genome, same contig, same strand), because the programs number
their genes independently:
  1. "exact_3prime": the gene's 3' end (the end where translation stops) is at the same coordinate.
  2. "overlap": otherwise, the pangenome gene that overlaps by at least 50% of the shorter gene
     (the one with the largest overlap if several).
  3. "none": nothing found (reported, never guessed).

Each PADLOC gene also gets two labels:
  group     = named system | PDC candidate | HEC candidate | dXTPase | DMS_other | other (loose) model
              (names from PADLOC's own system column; PDC- and HEC- are PADLOC's candidate systems)
  df_status = "also_DefenseFinder" if the same position (same contig and strand, 50% overlap)
              is a gene of a DefenseFinder system, else "PADLOC_only"

This is descriptive. It does not say which finder is right, and it gives no p-values (the genomes
are related, so they are not independent observations).

Run from the project folder:   python3 map_padloc_to_pangenome.py
Optional 5 words (another pangenome): LIST  PANGENOME_DIR  PADLOC_DIR  DF_GENES_FILE  OUT_PREFIX
Needs only Python 3 (no extra packages).

Inputs : bp_ppanggolin_153.list, pangenome_153/table/<accession>.tsv, padloc_153/*/<accession>*_padloc.csv,
         bp_defense_genes_pangenome.tsv
Outputs: bp_padloc_genes_pangenome.tsv      (one row per PADLOC gene of a system)
         bp_padloc_pangenome_summary.csv    (one row per group of genes: n and % by partition / RGP / spot)
"""
import csv
import glob
import os
import sys
from collections import defaultdict, Counter

args = sys.argv[1:]
LIST_FILE = args[0] if len(args) > 0 else "bp_ppanggolin_153.list"
PAN_DIR = args[1] if len(args) > 1 else "pangenome_153"
PADLOC_DIR = args[2] if len(args) > 2 else "padloc_153"
DF_FILE = args[3] if len(args) > 3 else "bp_defense_genes_pangenome.tsv"
OUT_PREFIX = args[4] if len(args) > 4 else "bp_padloc"
PAN_TABLE_DIR = os.path.join(PAN_DIR, "table")
MIN_OVERLAP_FRACTION = 0.5


def three_prime(start, end, strand):
    return end if strand == "+" else start


def match_gene(contig, start, end, strand, by_contig):
    """Same rule as map_defense_to_pangenome.py. by_contig[contig] = list of (start, end, strand, payload)."""
    best, best_ov = None, 0
    length = end - start + 1
    for (s, e, st, payload) in by_contig.get(contig, []):
        if st != strand:
            continue
        if three_prime(s, e, st) == three_prime(start, end, strand):
            return payload, "exact_3prime"
        ov = min(end, e) - max(start, s) + 1
        if ov <= 0:
            continue
        shorter = min(length, e - s + 1)
        if ov / shorter >= MIN_OVERLAP_FRACTION and ov > best_ov:
            best, best_ov = payload, ov
    if best is not None:
        return best, "overlap"
    return None, "none"


def read_pangenome_table(path):
    by_contig = defaultdict(list)
    with open(path, newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            a, b = int(row["start"]), int(row["stop"])
            by_contig[row["contig"]].append((min(a, b), max(a, b), row["strand"], row))
    return by_contig


def padloc_group(name):
    if name.startswith("PDC-"):
        return "PDC candidate"
    if name.startswith("HEC-"):
        return "HEC candidate"
    if name == "DMS_other":
        return "DMS_other"
    if name.endswith("_other"):
        return "other (loose) model"
    if name == "dXTPase":
        return "dXTPase"
    return "named system"


# ---------------------------------------------------------------- DefenseFinder genes (by position)
if not os.path.isfile(DF_FILE):
    sys.exit("Not found: %s   (are you in the project folder?)" % DF_FILE)
df_by_genome = defaultdict(lambda: defaultdict(list))   # genome -> contig -> intervals
df_rows = {}                                              # distinct DF genes, for the summary
with open(DF_FILE, newline="") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        a, b = int(r["start"]), int(r["end"])
        key = (r["genome"], r["contig"], min(a, b), max(a, b), r["strand"])
        if key in df_rows:
            continue
        df_rows[key] = r
        df_by_genome[r["genome"]][r["contig"]].append((min(a, b), max(a, b), r["strand"], key))

if not os.path.isfile(LIST_FILE):
    sys.exit("Not found: %s   (are you in the project folder?)" % LIST_FILE)
accs = []
with open(LIST_FILE) as fh:
    for line in fh:
        line = line.rstrip("\n")
        if line:
            accs.append(line.split("\t")[0])

ACC_SET = set(accs)
out_cols = ["genome", "padloc_system", "system_number", "group", "padloc_gene", "contig", "start", "end",
            "strand", "match_method", "pp_gene", "family", "partition", "nb_copy_in_genome", "RGP", "Spot",
            "Module", "df_status"]

problems = []
method_counts = Counter()
pl_seen_df_keys = set()          # DF genes that overlap a PADLOC gene
group_rows = defaultdict(dict)   # group -> {distinct gene key: (partition, RGP, Spot)}
n_genomes_done = 0
n_rows = 0

with open(OUT_PREFIX + "_genes_pangenome.tsv", "w", newline="") as fo:
    w = csv.writer(fo, delimiter="\t")
    w.writerow(out_cols)
    for acc in accs:
        files = sorted(glob.glob(os.path.join(PADLOC_DIR, "*", acc + "*_padloc.csv")))
        tab = os.path.join(PAN_TABLE_DIR, acc + ".tsv")
        if not files:
            problems.append((acc, "no PADLOC result file"))
            continue
        if not os.path.isfile(tab):
            problems.append((acc, "missing " + tab))
            continue
        by_contig = read_pangenome_table(tab)
        n_genomes_done += 1
        done = set()
        with open(files[0], newline="") as fh:
            for r in csv.DictReader(fh):
                a, b = int(r["start"]), int(r["end"])
                start, end, strand, contig = min(a, b), max(a, b), r["strand"], r["seqid"]
                key = (r["system.number"], r["target.name"])
                if key in done:                       # a gene is listed once per system
                    continue
                done.add(key)
                grp = padloc_group(r["system"])
                row, how = match_gene(contig, start, end, strand, by_contig)
                dfkey, _ = match_gene(contig, start, end, strand, df_by_genome[acc])
                if dfkey is not None:
                    pl_seen_df_keys.add(dfkey)
                    status = "also_DefenseFinder"
                else:
                    status = "PADLOC_only"
                method_counts[how] += 1
                if row is None:
                    w.writerow([acc, r["system"], r["system.number"], grp, r["target.name"], contig, start,
                                end, strand, how, "", "", "", "", "", "", "", status])
                    part = rgp = spot = ""
                else:
                    w.writerow([acc, r["system"], r["system.number"], grp, r["target.name"], contig, start,
                                end, strand, how, row["gene"], row["family"], row["partition"],
                                row["nb_copy_in_genome"], row["RGP"], row["Spot"], row["Module"], status])
                    part, rgp, spot = row["partition"], row["RGP"], row["Spot"]
                n_rows += 1
                gkey = (acc, contig, start, end, strand)
                val = (part, rgp, spot)
                # a distinct gene is counted once inside each group it belongs to
                for g in ("PADLOC all genes", "PADLOC: " + grp, "PADLOC " + grp + ": " + status):
                    group_rows[g][gkey] = val
                if grp == "named system":
                    group_rows["PADLOC named systems: " + status][gkey] = val

# DefenseFinder genes, split by whether PADLOC also has a gene at the same position
for key, r in df_rows.items():
    if r["genome"] not in ACC_SET:
        continue
    val = (r["partition"], r["RGP"], r["Spot"])
    group_rows["DefenseFinder all genes"][key] = val
    which = "also_PADLOC" if key in pl_seen_df_keys else "DefenseFinder_only"
    group_rows["DefenseFinder genes: " + which][key] = val


def pct(n, d):
    return round(100.0 * n / d, 1) if d else ""


order = ["DefenseFinder all genes", "DefenseFinder genes: also_PADLOC", "DefenseFinder genes: DefenseFinder_only",
         "PADLOC all genes", "PADLOC named systems: also_DefenseFinder", "PADLOC named systems: PADLOC_only",
         "PADLOC: named system", "PADLOC: PDC candidate", "PADLOC: HEC candidate", "PADLOC: dXTPase",
         "PADLOC: DMS_other", "PADLOC: other (loose) model"]
rest = sorted(g for g in group_rows if g not in order)
cols = ["group", "n_genes", "n_with_pangenome_gene", "pct_persistent", "pct_shell", "pct_cloud",
        "pct_in_RGP", "pct_in_spot"]
with open(OUT_PREFIX + "_pangenome_summary.csv", "w", newline="") as fs:
    ws = csv.writer(fs)
    ws.writerow(cols)
    print()
    print("%-46s %7s %6s %6s %6s %6s %6s" % ("group", "genes", "pers%", "shell%", "cloud%", "RGP%", "spot%"))
    for g in order + rest:
        if g not in group_rows:
            continue
        vals = list(group_rows[g].values())
        matched = [v for v in vals if v[0] != ""]
        n, m = len(vals), len(matched)
        c = Counter(v[0] for v in matched)
        in_rgp = sum(1 for v in matched if v[1] != "")
        in_spot = sum(1 for v in matched if v[2] != "")
        line = [g, n, m, pct(c["persistent"], m), pct(c["shell"], m), pct(c["cloud"], m),
                pct(in_rgp, m), pct(in_spot, m)]
        ws.writerow(line)
        print("%-46s %7d %6s %6s %6s %6s %6s" % (g, n, line[3], line[4], line[5], line[6], line[7]))

print()
print("genomes in list:", len(accs), "| genomes with PADLOC file and pangenome table:", n_genomes_done)
print("PADLOC genes written:", n_rows)
print("PADLOC genes by match method:", dict(method_counts))
print("problems:", len(problems))
for p in problems[:15]:
    print("  ", p)
print("wrote", OUT_PREFIX + "_genes_pangenome.tsv", "and", OUT_PREFIX + "_pangenome_summary.csv")
print("Percentages use only genes that have a pangenome gene (n_with_pangenome_gene).")
