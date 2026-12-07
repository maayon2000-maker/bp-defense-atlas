#!/usr/bin/env python3
"""
check_spot28_ends.py   (script 34)
Why do 3 RGPs of spot_28 have only one border gene recorded? A border gene is missing when the RGP has no
gene before (or after) it on its contig, i.e. the RGP touches the end of the contig in the pangenome table.
This script lists those RGPs and, for each, where the RGP lies on its contig (first and last gene of the
contig, taken from pangenome_153/table/<genome>.tsv). Descriptive only.
Run from the project folder:   python3 check_spot28_ends.py
Needs: bp_spot_flanks_by_rgp.csv (made by script 29) and pangenome_153/table/
"""
import csv, os, sys
SPOT = sys.argv[1] if len(sys.argv) > 1 else "spot_28"
if not os.path.isfile("bp_spot_flanks_by_rgp.csv"):
    sys.exit("Not found: bp_spot_flanks_by_rgp.csv (are you in the project folder?)")
n_all = n_one = 0
for r in csv.DictReader(open("bp_spot_flanks_by_rgp.csv", newline="")):
    if r["Spot"] != SPOT:
        continue
    n_all += 1
    if r["left_family"] != "NA" and r["right_family"] != "NA":
        continue
    n_one += 1
    side = "left" if r["left_family"] == "NA" else "right"
    tab = os.path.join("pangenome_153", "table", r["genome"] + ".tsv")
    lo, hi, n = None, None, 0
    if os.path.isfile(tab):
        for t in csv.DictReader(open(tab, newline=""), delimiter="\t"):
            if t["contig"].strip() != r["contig"]:
                continue
            a, b = int(t["start"]), int(t["stop"])
            lo = min(a, b) if lo is None else min(lo, a, b)
            hi = max(a, b) if hi is None else max(hi, a, b)
            n += 1
    print("%s  contig %s  %s  lineage %s" % (r["genome"], r["contig"], r["RGP"], r.get("lineage", "")))
    print("   missing border: %s side;  RGP %s to %s (%s genes)" % (side, r["rgp_start"], r["rgp_end"], r["rgp_genes"]))
    print("   genes of this contig in the table: %d, first gene starts %s, last gene ends %s" % (n, lo, hi))
print("\n%s: %d RGPs in all, %d with only one border gene" % (SPOT, n_all, n_one))
