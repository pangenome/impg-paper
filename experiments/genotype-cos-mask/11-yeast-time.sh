#!/usr/bin/env bash
# Runtime cost of the mask on yeast: impg genotype cos on all 1,053 regions of one sample, one core, serially, with
# --node-mask none and repeat, three times each in alternation; prints total wall s per run.
# Usage: 11-yeast-time.sh IMPG SAMPLE CORE   (lambda01)
set -euxo pipefail
source "$(dirname "$0")/config.sh"
BIN=$1; s=$2; CORE=$3; tmp=$W/time.$s; mkdir -p "$tmp"
for rep in 1 2 3; do for k in none repeat; do
  t0=$(date +%s.%N)
  cut -f1-3 "$BED" | while read -r c a b; do
    g=$GG/graph/all/${c}_${a}_${b}; [ -s "$g/$s.gaf" ] || continue
    ref=$(grep -o "^>S288C#0#$c:[0-9]*-[0-9]*" "$g/paths.fa" | head -1 | cut -c2-)
    taskset -c "$CORE" "$BIN" genotype cos --graph "$g/g.gfa" --proj "$g/$s.proj_wq" --target-path "$ref" --ploidy 2 --top-n 1 --graph-contribution-model length-normalized --node-mask $k -t 1 > "$tmp/out.tsv" 2> "$tmp/err.log"
  done
  printf '%s\t%s\t%s\t%.2f\n' "$s" "$k" "$rep" "$(echo "$(date +%s.%N) - $t0" | bc)"
done; done
