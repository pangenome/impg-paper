#!/usr/bin/env bash
# Scores every setting (05-eval.py) and sums the run times per step (tables/runtime.tsv). Writes $W/tables/.
# Usage: 06-score.sh
set -euxo pipefail
source "$(dirname "$0")/config.sh"
mkdir -p $W/tables
runs="paf $(cut -d' ' -f1 $W/logs/sweep.all | grep -v '^paf$' | tr '\n' ' ')"
log "start score: $runs"
taskset -c $CORES python3 -I $W/scripts/05-eval.py $W $W/tables $runs 2> $W/logs/05-eval.log
{ printf 'setting\tstep\tchromosomes\twall_s\tuser_s\tmax_rss_kib\n'
  for r in $runs; do awk -F'\t' -v r=$r -v OFS='\t' '{n[$2]++; w[$2] += $3; u[$2] += $4; if ($5 > m[$2]) m[$2] = $5} END {for (s in n) print r, s, n[s], w[s], u[s], m[s]}' $W/runs/$r/time.tsv | sort -k2,2; done; } > $W/tables/runtime.tsv
cp $W/regions/regions.tsv $W/tables/regions.tsv
log "end score: $(ls $W/tables | tr '\n' ' ')"
