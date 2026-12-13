#!/bin/bash
# Before/after on tux08: impg graph on chrIV (-t 16, the hung setting) and chrV (-t 8, as the octopus02 chrV run) with
# impg 14b4840 (octopus02 binary), impg main b271cb8, and impg main with the fixed seqwish; collect compare.tsv.
# Usage: [BINS="main-swfix"] [TAG=compare2] compare-impg.sh   (on tux08)
set -euxo pipefail
W=${W:-/scratch/guarracino/tmp/impg-paper/seqwish-hang}; X=$(dirname "$(readlink -f "$0")")
declare -A BIN=([impg14]=$W/bin/impg14/impg [main2f0]=/moosefs/guarracino/tools/impg-main-2f053bd/impg [main2f0-gfasortfix]=/moosefs/guarracino/tools/impg-main-2f053bd-gfasortfix/impg [main]=/moosefs/guarracino/tools/impg-main-b271cb8/impg [main-swfix]=/moosefs/guarracino/tools/impg-main-b271cb8-swfix/impg)
declare -A T=([chrIV]=16 [chrV]=8)
mkdir -p $W/runs/${TAG:-compare}
printf "bin\tchr\tthreads\texit\twall_s\tgfa_md5\n" > $W/${TAG:-compare}.tsv
for c in chrV chrIV; do
  # chrIV hangs with the unfixed binaries, so the three binaries run side by side (1800 s limit)
  for b in ${BINS:-impg14 main main-swfix}; do "$X/run-graph.sh" ${BIN[$b]} $c ${T[$c]} $W/runs/${TAG:-compare}/$b-$c 1800 > $W/runs/${TAG:-compare}/$b-$c.log 2>&1 & done; wait
  for b in ${BINS:-impg14 main main-swfix}; do printf "%s\t%s\n" $b "$(tail -1 $W/runs/${TAG:-compare}/$b-$c/result.tsv)" >> $W/${TAG:-compare}.tsv; done
done
echo "$(date '+%F %T %Z') done"; cat $W/${TAG:-compare}.tsv
