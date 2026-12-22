#!/usr/bin/env bash
# Index the 466 HPRC r2 TPA with 48 threads. Usage: 04-index.sh before|after
# before: impg 9d150ec on $R/lists/tpa.txt (with the 466 .tpa.idx beside the TPA)
# after: feat/tpa-record-offsets on $O/lists/tpa.txt, symlinks in $O/tpa with no .tpa.idx beside them,
#        so any .tpa.idx impg read or wrote would have to appear in $O/tpa
set -euxo pipefail
source $(dirname $0)/config.sh
S=$1; mkdir -p $O/idx $O/tables $O/time $O/logs $O/lists $O/tpa
T=$O/tables/index.tsv
[ -f $T ] || echo -e "run\timpg\tthreads\twall_s\tuser_s\tsys_s\tmax_rss_kb\texit\tindex_bytes\ttpa_idx_in_list_dir" > $T
if [[ $S == before ]]; then B=$IMPG_BEFORE; L=$R/lists/tpa.txt; LD=$R/tpa
else
  B=$IMPG_AFTER; L=$O/lists/tpa.txt; LD=$O/tpa
  while read f; do ln -sfn $f $O/tpa/; done < $R/lists/tpa.txt
  sed "s#^$R/tpa/#$O/tpa/#" $R/lists/tpa.txt > $L
  [ $(wc -l < $L) -eq 466 ] && [ $(find $O/tpa -name '*.tpa' | wc -l) -eq 466 ] && [ $(find $O/tpa -name '*.idx' | wc -l) -eq 0 ]
fi
I=$O/idx/$S.t48.impg
log "start index $S on $(hostname), load $(cut -d' ' -f1-3 /proc/loadavg), $($B --version), list $L"
set +e; $TIME -v -o $O/time/index.$S.time $B index --alignment-list $L -i $I -t 48 -v 1 > $O/logs/index.$S.out 2> $O/logs/index.$S.err; ec=$?; set -e
log "end index $S exit $ec, load $(cut -d' ' -f1-3 /proc/loadavg)"; tail -5 $O/logs/index.$S.err
g() { awk -F': ' -v k="$1" '$0 ~ k {print $2}' $O/time/index.$S.time; }
w=$(g 'Elapsed \\(wall clock\\)' | awk '{n=split($1,a,":"); s=0; for(i=1;i<=n;i++) s=s*60+a[i]; print s}')
echo -e "index.$S\t$($B --version)\t48\t$w\t$(g 'User time')\t$(g 'System time')\t$(g 'Maximum resident')\t$ec\t$(stat -c %s $I)\t$(find $LD -maxdepth 1 -name '*.tpa.idx' | wc -l)" >> $T
[ $ec -eq 0 ]
log done
