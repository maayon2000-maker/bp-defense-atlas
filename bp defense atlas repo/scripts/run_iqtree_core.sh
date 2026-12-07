#!/bin/bash
# run_iqtree_core.sh  (Ubuntu)   Usage: bash run_iqtree_core.sh
# Maximum-likelihood core-genome tree with IQ-TREE on the variable sites (core_snps.aln).
#   -m MFP+ASC : ModelFinder picks the substitution model; +ASC corrects for the fact
#                that the alignment holds variable sites only (no constant sites)
#   -B 1000    : 1000 ultrafast bootstrap replicates (branch support)
#   -T AUTO    : IQ-TREE chooses the number of CPU threads
cd "/mnt/s/Self Project/bp_defense_atlas" || exit 1
aln=pangenome_153/msa_core/core_snps.aln
IQ=$(command -v iqtree3 || command -v iqtree2 || command -v iqtree)
if [ -z "$IQ" ]; then echo "IQ-TREE not found in this environment"; exit 1; fi
echo "IQ-TREE program: $IQ"; "$IQ" --version | head -1
echo "Sequences: $(grep -c '>' $aln)"
echo "Sites per sequence: $(awk '/^>/{n++; next} n==1{L+=length($0)} END{print L}' $aln)"
mkdir -p iqtree
nohup "$IQ" -s $aln -m MFP+ASC -B 1000 -T AUTO --prefix iqtree/bp_core > iqtree/run.log 2>&1 &
echo "Started. Watch with:  tail -n 5 iqtree/bp_core.log"
echo "Finished when iqtree/bp_core.treefile exists."
