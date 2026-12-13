#!/bin/bash
# Run seqwish 0a7e580 (rust-3 head) and the fixed seqwish on chrIV and chrV at 1 to 64 threads, 3 repeats each,
# with a 120 s limit, and collect exit code, wall time and GFA md5 in stress.tsv.
# Usage: [BINS="fix6acef06"] [TAG=stress2] stress-seqwish.sh   (on tux08, after the binaries are in $W/bin/seqwish-{0a7e580,fix}/seqwish)
set -euxo pipefail
W=${W:-/scratch/guarracino/tmp/impg-paper/seqwish-hang}; X=$(dirname "$(readlink -f "$0")")
declare -A FA=([chrIV]=$W/chrIV/chrIV.fa [chrV]=$W/chrV/chrV.fa)
declare -A PAF=([chrIV]=$W/snapshot/tmpDs55ll.paf [chrV]=$W/chrV/aln.paf)
mkdir -p $W/runs/${TAG:-stress}
[ -s $W/chrV/chrV.fa ] || zcat $W/chrV/chrV.fa.gz > $W/chrV/chrV.fa
printf "bin\tchr\tthreads\trep\texit\twall_s\tgfa_md5\n" > $W/${TAG:-stress}.tsv
for b in ${BINS:-0a7e580 fix}; do for c in chrIV chrV; do for t in 1 2 4 8 16 32 64; do
  # the old binary hangs on chrIV for minutes, so run its repeats in parallel
  for r in 1 2 3; do
    o=$W/runs/${TAG:-stress}/$b-$c-t$t-r$r
    if [ $b = 0a7e580 ]; then "$X/run-seqwish.sh" $W/bin/seqwish-$b/seqwish ${FA[$c]} ${PAF[$c]} $t $o 120 > $o.log 2>&1 &
    else "$X/run-seqwish.sh" $W/bin/seqwish-$b/seqwish ${FA[$c]} ${PAF[$c]} $t $o 120 > $o.log 2>&1; fi
  done; wait
  for r in 1 2 3; do printf "%s\t%s\t%s\t%s\t%s\n" $b $c $t $r "$(tail -1 $W/runs/${TAG:-stress}/$b-$c-t$t-r$r/result.tsv | cut -f2-)" >> $W/${TAG:-stress}.tsv; done
done; done; done
echo "$(date '+%F %T %Z') done"; cat $W/${TAG:-stress}.tsv
