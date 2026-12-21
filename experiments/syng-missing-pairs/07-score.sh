#!/usr/bin/env bash
# Scores every finished run with the scripts of syng-vs-paf-settings (05-eval.py: spanning precision, recall, F1, bp metrics,
# off-chromosome bp; 09-causes.py: missed and extra pairs by kind), then 04-classify.py, and writes tables/*.tsv.
# Usage: 07-score.sh
set -euxo pipefail
source "$(dirname "$0")/config.sh"
mkdir -p $W/eval $W/tables
runs=$(cd $W/runs && ls -d syng.*.done | sed 's/\.done$//' | sort)
log "start score: $runs"
for r in $runs; do
  [ -s $W/eval/$r.tsv ] || taskset -c $CORES python3 -I $S/scripts/05-eval.py $W $SPECIES $W/eval/$r.tsv $r 2> $W/eval/$r.log
done
taskset -c $CORES python3 -I $S/scripts/09-causes.py $W $SPECIES $W/tables/causes.tsv $runs 2> $W/logs/09-causes.log
{ head -1 $W/eval/syng.base.tsv; for r in $runs; do awk -F'\t' -v OFS='\t' '$5 == "off" && $7 == "cer42" && $8 == "all" && $9 == "all" {$3 = 30000; $4 = "10k"; print}' $W/eval/$r.tsv; done; } > $W/tables/metrics.all.tsv
{ printf 'run\tstep\twall_s\tuser_s\tmax_rss_kib\n'; for r in $runs; do for s in query refine0; do printf "$r\t$s\t%s\n" "$(cat $W/runs/$r/$s.time)"; done; done; } > $W/tables/runtime.tsv
python3 -I $W/scripts/04-classify.py $W $S $SPECIES $FA.fai $S/runs/syng.g30000.d10k $S/runs/paf.d20k $W/tables/classify \
  drop0=$W/runs/syng.drop0 mca0=$W/runs/syng.mca0 walk3=$W/runs/syng.walk3 walk1=$W/runs/syng.walk1 eb5k=$W/runs/syng.eb5k \
  slide=$W/runs/syng.slide slide3=$W/runs/syng.slide3 2> $W/logs/04-classify.log
cp $W/ends/ends.summary.tsv $W/tables/ends.summary.tsv
log "end score"
