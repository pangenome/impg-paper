#!/usr/bin/env bash
# Index size on every yeast alignment set that we have: impg main 5816381 (A) against the branch perf/index-entry-size a5e607e (C), lambda01.
# Usage: 20-entry-yeast.sh OUT.tsv   (4 sets at a time, 8 threads each)
set -euo pipefail
Y=/mnt/nvme3n1/guarracino/impg-paper/yeast235/align; M=/moosefs/guarracino/tmp/impg-paper; W=/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/idxfinal; mkdir -p $W; cd $W; export W
A=/moosefs/guarracino/tools/impg-main5816381/impg; C=/moosefs/guarracino/tools/impg-idx5816381/impg; export A C
one() { set -euo pipefail; read -r pan aligner fmt f <<< "$1"; k=$pan.$aligner.$fmt; ln -sfn "$f" "$k.$fmt"; r=""
  for v in A C; do /usr/bin/time -f '%e %M' -o $k.$v.t ${!v} index -a $k.$fmt -i $k.$v.impg -f -t 8 > $k.$v.log 2>&1; r+="$(stat -c %s $k.$v.impg)\t$(head -c 8 $k.$v.impg)\t$(tr ' ' '\t' < $k.$v.t)\t"; rm -f $k.$v.impg; done
  echo -e "$pan\t$aligner\t$fmt\t$(stat -Lc %s $f)\t${r%\\t}"; }; export -f one
{ for f in paf tpa 1aln; do for a in fastga/none wfmash/none wfmash/tree_5_2_0.05 wfmash/giant_0.99; do echo "yeast12 ${a/\//.} $f $Y/yeast12/$a/$f/aln/alignments.$f"; done; echo "yeast12nd fastga.none $f $Y/yeast12nd/fastga/none/$f/aln/alignments.$f"; done
  echo "sub48 fastga.none paf $M/night-recheck/input/sub48.paf"; for a in none tree_5_2_0.05 giant_0.99; do echo "sub48 wfmash.$a paf $M/sub48-y3/$a/aln/alignments.paf"; done; } > list
echo -e "pangenome\talignments\tformat\talignment_bytes\tmain_bytes\tmain_format\tmain_wall_s\tmain_rss_kb\tbranch_bytes\tbranch_format\tbranch_wall_s\tbranch_rss_kb" > $1
taskset -c 64-127,192-255 nice xargs -a list -d '\n' -P 4 -I{} bash -c 'one "{}"' | sort >> $1
echo "rows $(($(wc -l < $1) - 1)) of $(wc -l < list)"
