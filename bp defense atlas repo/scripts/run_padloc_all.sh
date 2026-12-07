#!/usr/bin/env bash
# run_padloc_all.sh
# Runs PADLOC (a second tool that finds anti-phage defense systems) on every genome in a list.
# Safe to stop and start again: genomes that already finished are skipped.
#
# Usage (inside the project folder, with the padloc conda environment active):
#   bash run_padloc_all.sh                       # 2 genomes at a time x 4 cores = 8 threads, stops starting new genomes after 120 min
#   bash run_padloc_all.sh LIST OUTFOLDER JOBS CPU MAXMIN
# Defaults: LIST=bp_ppanggolin_153.list  OUTFOLDER=padloc_153  JOBS=2  CPU=4  MAXMIN=120
# MAXMIN = time limit in minutes (0 = no limit). When the limit is reached, genomes already running are
# allowed to finish; no new genome is started. Run the same command again to continue with the rest.
#
# Output: OUTFOLDER/<genome>/<genome>_padloc.csv   (one folder per genome)
#         OUTFOLDER/<genome>/run.log               (a genome is finished when this log says "Writing output")

LIST="${1:-bp_ppanggolin_153.list}"
OUT="${2:-padloc_153}"
JOBS="${3:-2}"
CPU="${4:-4}"
MAXMIN="${5:-120}"

if ! command -v padloc >/dev/null 2>&1; then
  echo "padloc not found. Run: conda activate padloc"; exit 1
fi
if [ ! -f "$LIST" ]; then
  echo "List file not found: $LIST (are you in the project folder?)"; exit 1
fi
mkdir -p "$OUT"
# Time limit: seconds after which no new genome is started (PADLOC_LIMIT_SECONDS is only for testing)
LIMIT_S="${PADLOC_LIMIT_SECONDS:-$((MAXMIN*60))}"
if [ "$LIMIT_S" -gt 0 ]; then DEADLINE=$(( $(date +%s) + LIMIT_S )); else DEADLINE=0; fi
export OUT CPU DEADLINE

# Build the to-do list: skip genomes whose log already says the output was written
: > "$OUT/todo.txt"
while IFS=$'\t' read -r name fna; do
  [ -z "$fna" ] && continue
  stem=$(basename "$fna" .fna)
  if [ -f "$OUT/$stem/run.log" ] && grep -q "Writing output" "$OUT/$stem/run.log"; then
    continue
  fi
  echo "$fna" >> "$OUT/todo.txt"
done < "$LIST"

echo "genomes in list : $(wc -l < "$LIST")"
echo "genomes to run  : $(wc -l < "$OUT/todo.txt")  (running $JOBS at a time, $CPU cores each, time limit $MAXMIN min; 0 = none)"

run_one() {
  fna="$1"
  stem=$(basename "$fna" .fna)
  if [ "$DEADLINE" -gt 0 ] && [ "$(date +%s)" -ge "$DEADLINE" ]; then return 0; fi   # time limit reached: do not start this genome
  mkdir -p "$OUT/$stem"
  padloc --fna "$fna" --outdir "$OUT/$stem" --cpu "$CPU" > "$OUT/$stem/run.log" 2>&1
}
export -f run_one

xargs -a "$OUT/todo.txt" -P "$JOBS" -I{} bash -c 'run_one "$1"' _ {}

done_n=$(grep -l "Writing output" "$OUT"/*/run.log 2>/dev/null | wc -l)
echo "loop ended. genomes with a finished log: $done_n of $(wc -l < "$LIST")"
if [ "$done_n" -lt "$(wc -l < "$LIST")" ]; then echo "Not all genomes are done. Run the same command again to continue."; fi
