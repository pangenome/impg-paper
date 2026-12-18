#!/usr/bin/env bash
# Cost of the deterministic path SGD alone: gfasort 1023568 (impg's pin) -p Ygs on the final GFA of det.1 per region,
# 3 runs each of -t 8 Hogwild, -t 8 --deterministic, -t 1; pinned to CPUs 0-3,24-27 of octopus06, nothing else running.
set -euxo pipefail
N=/scratch/guarracino/tmp/impg-paper/nondet; S=$(cd "$(dirname "$0")" && pwd); O=$N/sortbench; mkdir -p $O
: > $O/sortbench.tsv
for r in chr15_41380371_41402519 chr15_50423949_50528877 chr16_70701860_71230722; do
  for k in 1 2 3; do
    for m in hog8 det8 t1; do
      case $m in hog8) a="-t 8";; det8) a="-t 8 --deterministic";; t1) a="-t 1";; esac
      taskset -c 0-3,24-27 python3 -I $S/gtime.py $O/time $N/bin-main/gfasort -i $N/runs/det.1/$r/g.gfa -o $O/out.gfa -p Ygs $a 2> $O/$r.$m.$k.log
      printf '%s\t%s\t%s\t%s\t%s\n' "$r" "$m" "$k" "$(md5sum < $O/out.gfa | cut -c1-12)" "$(cat $O/time)" >> $O/sortbench.tsv
    done
  done
done
rm $O/out.gfa; cat $O/sortbench.tsv
