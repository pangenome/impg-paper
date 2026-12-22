#!/usr/bin/env bash
# One query per region of $R/lists/regions.tsv (100 per size), serial, 1 thread, GNU time -v, as hprc-index/scripts/05-query.sh.
# Usage: 05-query.sh SETTING [SIZE]; SETTING: before.approx, after.approx (--approximate, no sequences), after.exact (--sequence-list)
set -euxo pipefail
source $(dirname $0)/config.sh
S=$1; SIZE=${2:-all}
mkdir -p $O/out/$S $O/tables $O/time/q
T=$O/tables/query.$S.tsv
[ -f $T ] || echo -e "id\tsize\tregion\tsetting\twall_s\tmax_rss_kb\texit\trows" > $T
case $S in
  before.approx) cmd=($IMPG_BEFORE query -i $R/idx/tpa.t48.impg --alignment-list $R/lists/tpa.txt --approximate);;
  after.approx) cmd=($IMPG_AFTER query -i $O/idx/after.t48.impg --alignment-list $O/lists/tpa.txt --approximate);;
  after.exact) cmd=($IMPG_AFTER query -i $O/idx/after.t48.impg --alignment-list $O/lists/tpa.txt --sequence-list $R/lists/fa.txt);;
  *) echo "unknown setting $S" >&2; exit 1;;
esac
log "start $S $SIZE on $(hostname), load $(cut -d' ' -f1-3 /proc/loadavg): ${cmd[*]}"
tail -n +2 $R/lists/regions.tsv | while IFS=$'\t' read id size chrom start end; do
  [[ $SIZE == all || $SIZE == $size ]] || continue
  grep -q -P "^$id\t" $T && { log "skip $id (done)"; continue; }
  reg=$chrom:$start-$end
  set +e; $TIME -v -o $O/time/q/$S.$id.time "${cmd[@]}" -r $reg -o bed -d 10000 -t 1 -v 0 > $O/out/$S/$id.bed 2> $O/out/$S/$id.err; ec=$?; set -e
  w=$(awk -F': ' '/Elapsed \(wall clock\)/{n=split($2,a,":"); s=0; for(i=1;i<=n;i++) s=s*60+a[i]; print s}' $O/time/q/$S.$id.time)
  m=$(awk -F': ' '/Maximum resident/{print $2}' $O/time/q/$S.$id.time)
  echo -e "$id\t$size\t$reg\t$S\t$w\t$m\t$ec\t$(wc -l < $O/out/$S/$id.bed)" >> $T
  log "$S $id $reg wall $w s rss $m kB exit $ec rows $(wc -l < $O/out/$S/$id.bed), load $(cut -d' ' -f1 /proc/loadavg)"
  [ $ec -eq 0 ] || { cat $O/out/$S/$id.err >&2; exit 1; }
done
log "done $S $SIZE; .tpa.idx in $O/tpa: $(find $O/tpa -maxdepth 1 -name '*.idx' | wc -l)"
