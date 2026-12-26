#!/usr/bin/env bash
# Time, memory and disk of the index and the queries: impg 46ffa18 (A), 28 byte tree entry (B), the same with shorter entries on disk (C), octopus09 alone, in turn.
# 466 HPRC r2 TPA: index with 48 threads 3 times each, stats (loads every tree), one query per region (exact and transitive: A and C, B and C differ only in how a tree is read). sub48 FastGA PAF: index and tiles, 5 times each.
# Usage: 17-entry-time.sh submit (octopus01) | run (octopus09)
set -euxo pipefail
W=/moosefs/guarracino/tmp/impg-paper/hprc-index; H=$W/entry28/time
if [[ $1 == submit ]]; then mkdir -p $H; sbatch --parsable -w octopus09 --exclusive -J e28.time -o $H/run.log --wrap "bash $(realpath $0) run"; exit; fi
source $W/main-src/config.sh
declare -A X=([A]=/moosefs/guarracino/tools/impg-main-46ffa18/impg [B]=/moosefs/guarracino/tools/impg-entry28/impg [C]=/moosefs/guarracino/tools/impg-short28/impg); turn() { local n=$1 v=(${2:-A B C}); for ((i = 0; i < ${#v[@]}; i++)); do echo ${v[(i + n) % ${#v[@]}]}; done; }; O=$R/entry28; mkdir -p $O/{tables,out}; F=$O/tables/runs.tsv
log "$(cat /moosefs/guarracino/tools/{impg-main-46ffa18,impg-entry28,impg-short28}/BUILD.txt)"
echo -e "set\tbinary\trun\tstep\tregion\twall_s\tuser_s\tsys_s\tmax_rss_kb\texit" > $F
rm -f $O/load.stop; (while [ ! -e $O/load.stop ]; do echo -e "$(date '+%F %T %Z')\t$(cut -d' ' -f1-3 /proc/loadavg)"; sleep 30; done > $O/tables/load.tsv) & trap "touch $O/load.stop" EXIT
t() { local k=$1 rc=0; shift; $TIME -f '%e\t%U\t%S\t%M' -o $O/t "$@" || rc=$?; echo -e "$k\t$(tail -1 $O/t)\t$rc" >> $F; return $rc; }
size() { echo -e "$1\t$2\t$(head -c 8 $3)\t$(stat -c %s $3)\t$(md5sum < $3 | cut -c1-32)" >> $O/tables/size.tsv; }
echo -e "set\tbinary\tmagic\tbytes\tmd5" > $O/tables/size.tsv
# 48 yeast haplotypes
Y=/moosefs/guarracino/tmp/impg-paper/night-recheck/input; cp $Y/{sub48.paf,sub48.fa,sub48.fa.fai,y12.tiles.bed} $O/
for n in 1 2 3 4 5; do for b in $(turn $n); do
  t "sub48\t$b\t$n\tindex\t-" ${X[$b]} index -a $O/sub48.paf -i $O/sub48.$b.impg -f -t 48 > $O/out/log 2>&1; size sub48 $b $O/sub48.$b.impg
  for m in "" "-x -m 2"; do t "sub48\t$b\t$n\ttiles$m\t-" ${X[$b]} query -a $O/sub48.paf -i $O/sub48.$b.impg -b $O/y12.tiles.bed -d 0 $m -o bed -t 1 > "$O/out/sub48.$b${m// /}" 2> $O/out/log; done
  t "sub48\t$b\t$n\tstats\t-" ${X[$b]} stats -a $O/sub48.paf -i $O/sub48.$b.impg -t 1 > $O/out/sub48.$b.stats 2> $O/out/log; done; done
for x in "" -x-m2 .stats; do for b in B C; do cmp $O/out/sub48.A$x $O/out/sub48.$b$x; done; done; log "sub48 done, equal outputs"
# human
S="--alignment-list $R/main-46ffa18/tpa.txt"; xargs cat < $R/main-46ffa18/tpa.txt > /dev/null
for n in 1 2 3; do for b in $(turn $n); do
  t "hprc\t$b\t$n\tindex\t-" ${X[$b]} index $S -i $O/tpa.$b.impg -f -t 48 -v 1 > $O/out/index.$b.$n.log 2>&1; size hprc $b $O/tpa.$b.impg; log "index $b $n"; done; done
for n in 1 2 3; do for b in $(turn $n); do t "hprc\t$b\t$n\tstats\t-" ${X[$b]} stats $S -i $O/tpa.$b.impg -t 48 > $O/out/stats.$b 2> $O/out/log; done; cmp $O/out/stats.A $O/out/stats.B; cmp $O/out/stats.A $O/out/stats.C; done; log "stats done"
query() { # STEP SIZE RUN VERSIONS options: every region of that size, the versions in turn
  local s=$1 z=$2 n=$3 V=$4 k=0; shift 4; while IFS=$'\t' read -r id size chrom start end; do [[ $size == $z ]] || continue; k=$((k + 1))
    for b in $(turn $k "$V"); do t "hprc\t$b\t$n\t$s.$z\t$id" ${X[$b]} query $S -i $O/tpa.$b.impg -r $chrom:$start-$end -o bed -d 10000 -v 0 "$@" > $O/out/q.$b 2> $O/out/log; done
    for b in $V; do cmp $O/out/q.A $O/out/q.$b; done; echo -e "$s\t$z\t$id\t$(wc -l < $O/out/q.A)" >> $O/tables/equal.tsv; done < <(tail -n +2 $R/lists/regions.tsv); log "query $s $z $n done"; }
for z in 10000 100000 1000000 10000000; do for n in 1 2 3; do query approx $z $n "A B C" --approximate -t 1; done; query exact $z 1 "A C" --sequence-list $R/lists/fa.txt -t 1; done
query transitive 10000 1 "A C" --approximate -x -m 2 --min-transitive-len 101 -t 48
mkdir -p $H; cp $O/tables/*.tsv $H/; log "all done"
