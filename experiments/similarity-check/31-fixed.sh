#!/usr/bin/env bash
# impg with the shared bases, the axes and the signs fixed (4b0aafd, merged as 901a9cb, PORTABLE=1, bin/impg-fixed) on every region and on the tests of the signs.
# Usage: 31-fixed.sh runs CPUS GB | signs CPUS | table (octopus02). Output in tables/fixed*.tsv
set -euxo pipefail
source /moosefs/guarracino/tmp/impg-paper/similarity-check/scripts/config.sh
O=$L/fixed; N=$W/bin/impg-fixed; mkdir -p $O/out $O/signs $O/tmp; export TMPDIR=$O/tmp; log "start $1 on $(hostname)"
if [ $1 = runs ]; then
  awk -F'\t' -v c="$N similarity -a $PAF -i $IDX --sequence-files $FA -d $D -t 1 --gfa-engine poa --delim '#' --delim-pos 2" -v o=$O/out 'NR == FNR {if ($2 == "hap") m[$1] = $7; next}
    {for (p = 0; p < 2; p++) printf "%.2f\t%s -r '"'%s:%d-%d'"' %s > %s/%s.%s 2> %s/%s.%s.log\n", m[$4] * 1.05 / 976562 + .2, c, $1, $2, $3, p ? "--pca --pca-components 10" : "", o, $4, p ? "pca10" : "hap", o, $4, p ? "pca10" : "hap"}' $W/runs.tsv <(cat $W/bed/genes.bed $W/bed/windows.bed) | sort -k1,1gr > $O/jobs
  wc -l $O/jobs; timed fixed.runs $PY $W/scripts/sched.py $2 $3 < $O/jobs
elif [ $1 = signs ]; then
  for k in on.1 on.2 on.3 on.4 on.5 on.6 off.1 off.2 off.3; do
    x=(); if [ ${k%.*} = off ]; then x=(--polarize-n-prev 0); fi
    timed fixed.signs.$k $N similarity -a $PAF -i $IDX --sequence-files $FA -b $L/signs/yeast.bed -d $D -t $2 --gfa-engine poa --delim '#' --delim-pos 2 --pca "${x[@]}" > $O/signs/$k.tsv 2> $O/signs/$k.log
  done
  $PY $W/scripts/signs.py runs $O/signs on off > $W/tables/fixed.signs.yeast.tsv; cat $W/tables/fixed.signs.yeast.tsv
  S=$W/signs; run() { local n=$1; shift; $N similarity -a $S/$n.paf -i $S/$n.impg --sequence-files $S/$n.fa -b $S/$n.bed -d 0 --gfa-engine poa --delim '#' --delim-pos 2 --pca -t 1 "$@"; }
  for i in $(seq 20); do run s > $O/signs/s.$i.tsv 2> $O/signs/s.$i.log; done
  { echo -e "test\twindows\tn\tresult\tmeaning"; echo -e "identical_runs\t20\t20\t$(md5sum $O/signs/s.*.tsv | cut -d' ' -f1 | sort -u | wc -l)\tdifferent outputs of n identical runs"
    for n in all missing; do run $n > $O/signs/$n.pca.tsv 2> $O/signs/$n.pca.log; $PY $W/scripts/signs.py check $O/signs/$n.pca.tsv; done; } > $W/tables/fixed.signs.tsv; cat $W/tables/fixed.signs.tsv
else timed fixed.table $PY $W/scripts/31-fixed.py $W $L; fi
touch $O/$1.done; log "done $1"
