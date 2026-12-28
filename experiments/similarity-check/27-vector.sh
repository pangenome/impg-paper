#!/usr/bin/env bash
# The vector build of impg 46ffa18 on every region: does it print what SPOA with vector instructions gives (21-spoa.sh, build native), and does the rule on the Jaccard
# similarity hold for it? Usage: 27-vector.sh CPUS GB (octopus02, 1 hour on 24 CPUs); 27-vector.sh table
set -euxo pipefail
source /moosefs/guarracino/tmp/impg-paper/similarity-check/scripts/config.sh
O=$L/vector; mkdir -p $O
if [ $1 != table ]; then
  awk -F'\t' -v c="$W/bin/impg-vector similarity -a $PAF -i $IDX --sequence-files $FA -d $D -t 1 --gfa-engine poa" -v o=$O 'NR == FNR {if ($2 == "ind") m[$1] = $7; next} {printf "%.2f\t%s -r '"'%s:%d-%d'"' > %s/%s.ind 2> %s/%s.log\n", m[$4] * 1.05 / 976562 + .2, c, $1, $2, $3, o, $4, o, $4}' $W/runs.tsv $W/bed/genes.bed $W/bed/windows.bed | sort -k1,1gr > $W/pairs/vector.jobs
  timed vector $PY $W/scripts/sched.py $1 $2 < $W/pairs/vector.jobs
fi
timed vector_table $PY $W/scripts/27-vector.py $W $L
