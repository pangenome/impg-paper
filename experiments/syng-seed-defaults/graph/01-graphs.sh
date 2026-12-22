#!/usr/bin/env bash
# SYNG graphs of the 566 tiles (5, 20, 100 kb) of sub48 and the 333 human regions with `impg query -o gfa:syng`, min-run 3, 4 or 5 (consecutive shared syncmers
# that let sequences share a node), same homologs in all (4 syncmers per seed, filter 0.1, -d 10k). Usage: 01-graphs.sh   (writes $W/graph/{yeast,human}/rN/*.gfa)
set -euxo pipefail
source "$(dirname "$0")/../config.sh"
G=$W/graph; mkdir -p $G/tmp $G/human $G/yeast; export TMPDIR=$G/tmp; rm -f $G/graphs.done
OPT="--syng-max-chain-gap 30000 --syng-seed-walk-anchors 4 --syng-min-chain-ratio 0.1 -d 10k --force-large-region -t 4 -v 1"
grep -P '\ttile' $S/regions/regions.bed | split -n l/12 -d - $G/yeast/bed.
run() { local o=$1; shift; mkdir -p $o; /usr/bin/time -f '%e\t%U\t%M' -a -o $o/time taskset -c $CORES $TILED query $OPT "$@" -O $o 2>> $o/err.${o##*/}; }
export -f run; export OPT TILED CORES G S FA48 CH GH
{ for r in 3 4 5; do for b in $G/yeast/bed.*; do echo "run $G/yeast/r$r -a $S/syng/sub48.syng --sequence-files $FA48 -b $b -o gfa:syng:mask,min-run=$r"; done
  for b in $CH/regions/bed.*.bed; do C=$(basename $b .bed); C=${C#bed.}; echo "run $G/human/r$r -a $GH/fair/syng/$C/panel --sequence-files $GH/partitions/$C.fa.gz $GH/graph-ref/$C.grch38.fa.gz -b $b -o gfa:syng:mask,min-run=$r"; done; done; } \
  | xargs -P 12 -d '\n' -I{} bash -euo pipefail -c '{}'
for d in $G/{yeast,human}/r?; do echo "$d $(ls $d/*.gfa | wc -l) graphs"; done; echo 0 > $G/graphs.done
