#!/usr/bin/env bash
# untangle -w auto with cut points placed through the SYNG chain anchors (build B) against the realigned placement (build A):
# chrIII (tuned case) and the 17 S288C#0 chromosomes (holdout) with 07-untangle-auto.sh, then 20-auto-compare.py (cut points,
# rank-1 haplotype per bp, both against the FastGA PAF run). Usage: 20-auto-anchors.sh <build A> <build B>
set -euxo pipefail
source "$(dirname "$0")/config.sh"
a=$1; b=$2
log "start: A $a, B $b"
for n in $a $b; do
  O=$W/untangle/chrIII-$n; mkdir -p $O; echo S288C#0#chrIII > $O/q.txt; grep -v '^S288C#' $CER > $O/r.txt
  taskset -c $CORES /usr/bin/time -v -o $O/syng.time $W/bin/$n.impg untangle -a $SYNG --syng-max-chain-gap $GAP --sequence-files $SFA \
    -Q $O/q.txt -R $O/r.txt -w auto -m 1k -n 5 --cut-points-output $O/syng.cuts.tsv -t $THREADS -v 1 > $O/syng.bedpe 2> $O/syng.log
  log "chrIII $n: $(grep -vc '^#' $O/syng.bedpe) rows, $(grep -E 'Elapsed|Maximum res' $O/syng.time | awk '{print $NF}' | tr '\n' ' ')"
  grep -a 'done in' $O/syng.log | cut -c1-140 >&2
done
for n in $a $b; do bash $(dirname "$0")/07-untangle-auto.sh $n; done
for s in chrIII auto; do
  /usr/bin/python3 -I $(dirname "$0")/20-auto-compare.py $SFA.fai $a=$W/untangle/$s-$a/syng $b=$W/untangle/$s-$b/syng paf=$W/untangle/auto-$a/paf \
    > $W/untangle/compare-$s-$a-$b.tsv
  cat $W/untangle/compare-$s-$a-$b.tsv >&2
done
log end
