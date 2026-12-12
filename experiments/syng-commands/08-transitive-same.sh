#!/usr/bin/env bash
# impg query -x -m 2 on the SYNG index of yeast12-cer, impg main ($MAINB) against a build: the SYNG transitive query must not change
# (query_transitive_with_sources refactor). Then depth -x --use-BFS and similarity -x on one region, which main refuses.
# Usage: 08-transitive-same.sh <build name> (binary copied to $W/bin/<name>.impg)
set -euxo pipefail
source "$(dirname "$0")/config.sh"
U=$W/bin/$1.impg; O=$W/transitive/$1; mkdir -p $O
for r in S288C#0#chrVI:54092-56032 S288C#0#chrIII:91467-102883 S288C#0#chrV:111300-122351; do
  for b in main=$MAINB new=$U; do
    taskset -c $CORES /usr/bin/time -f "%e s %M kB" -o $O/${b%%=*}.$r.time ${b#*=} query -a $SYNG --sequence-files $SFA -r $r -x -m 2 -d 100 \
      --syng-max-chain-gap $GAP -o bed -t $THREADS > $O/${b%%=*}.$r.bed 2> $O/${b%%=*}.$r.log
  done
  cmp $O/main.$r.bed $O/new.$r.bed
  log "query -x $r: $(wc -l < $O/new.$r.bed) rows, identical; main $(cat $O/main.$r.time), new $(cat $O/new.$r.time)"
done
taskset -c $CORES $U depth -a $SYNG --sequence-files $SFA --syng-max-chain-gap $GAP -r S288C#0#chrV:111300-122351 -x -m 2 --use-BFS \
  -O $O/depth.bfs -t $THREADS 2> $O/depth.bfs.log
log "depth -x --use-BFS: $(grep -vc '^#' $O/depth.bfs.depth.tsv) intervals, depths $(grep -v '^#' $O/depth.bfs.depth.tsv | cut -f4 | sort | uniq -c | tr -s ' ' | tr '\n' ',')"
taskset -c $CORES $U similarity -a $SYNG --sequence-files $SFA --syng-max-chain-gap $GAP -r S288C#0#chrV:111300-122351 -x -m 2 -d 100 \
  --gfa-engine poa -t $THREADS > $O/similarity.x.tsv 2> $O/similarity.x.log
log "similarity -x: $(($(wc -l < $O/similarity.x.tsv) - 1)) pairs"
log end
