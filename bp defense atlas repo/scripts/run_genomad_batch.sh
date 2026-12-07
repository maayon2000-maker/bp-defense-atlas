#!/bin/bash
# Usage: bash run_genomad_batch.sh N   (N = 1..5; 31 genomes per batch, about 1.5 hours)
cd "/mnt/s/Self Project/bp_defense_atlas"
b=$1
start=$(( (b-1)*31 + 1 ))
end=$(( b*31 ))
mkdir -p genomad/out
ls pangenome_153/table/*.tsv | sed -n "${start},${end}p" > genomad/batch_$b.txt
while read t; do
  acc=$(basename "$t" .tsv)
  f=$(ls fna/${acc}_* 2>/dev/null | head -1)
  if [ -z "$f" ]; then echo "NO FASTA for $acc" >> genomad/missing.txt; continue; fi
  if ls genomad/out/$acc/*_summary/*_virus_summary.tsv >/dev/null 2>&1; then continue; fi
  rm -rf "genomad/out/$acc"
  genomad end-to-end --cleanup --splits 8 "$f" genomad/out/$acc genomad/genomad_db >> genomad/run.log 2>&1 < /dev/null
  echo "$(date +%H:%M) batch $b finished $acc" >> genomad/progress.txt
done < genomad/batch_$b.txt
echo "$(date +%H:%M) BATCH $b DONE" >> genomad/progress.txt
