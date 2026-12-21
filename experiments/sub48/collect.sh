#!/usr/bin/env bash
# Copy the small sub48 tables from lambda01 (step 07) and octopus (Y3 tile projections), compute Y3, Y7, Y8, draw the figure.
# Usage: collect.sh   (on the laptop, after 01-run.sh and the three y3-align.sh runs wrote their done files)
set -euxo pipefail
HERE=$(cd "$(dirname "$0")" && pwd); R=$HERE/results; PP=$HERE/../paper-placeholders
L=/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/sub48; A=$L/analysis/sub48; F5=$A/fig5/fastga.none.paf
O=/moosefs/guarracino/tmp/impg-paper/sub48-y3
mkdir -p "$R/introgression" "$R/y3"
scp -q "lambda01:$F5/depth.summary.txt" "lambda01:$F5/depth.log" "lambda01:$F5/phr.tsv" "lambda01:$A/steps.tsv" "lambda01:$A/scripts.tsv" \
  "lambda01:$A/fig5/introgression.log" "lambda01:$L/logs/run.log" "$R/"
rsync -a "lambda01:$A/fig5/introgression/" "$R/introgression/"
for s in none giant_0.99 tree_5_2_0.05; do
  [ "$(ssh octopus01 cat "$O/$s.done")" = 0 ] || { echo "Y3 $s not done"; exit 1; }
  mkdir -p "$R/y3/$s"; rsync -a "octopus01:$O/$s/tiles.x.m[123].bed" "octopus01:$O/$s/time.tsv" "$R/y3/$s/"
  scp -q "octopus01:$O/y3-align.$s.log" "$R/y3/"
done
python3 -I "$PP/y3-recall.py" "$R/y3" > "$R/y3.recall.tsv"
python3 -I "$HERE/y3-recall-unique.py" "$R/y3" > "$R/y3.recall.unique.tsv"
# Y3 on the 43 S. cerevisiae haplotypes only (SUB=sub43 y3-align.sh), all three sets rerun on them
O43=/moosefs/guarracino/tmp/impg-paper/sub43-y3
for s in none giant_0.99 tree_5_2_0.05; do
  [ "$(ssh octopus01 cat "$O43/$s.done")" = 0 ] || { echo "Y3 sub43 $s not done"; exit 1; }
  mkdir -p "$R/y3-sub43/$s"; rsync -a "octopus01:$O43/$s/tiles.x.m[123].bed" "octopus01:$O43/$s/time.tsv" "$R/y3-sub43/$s/"
  scp -q "octopus01:$O43/y3-align.$s.log" "$R/y3-sub43/"
done
python3 -I "$HERE/y3-recall-unique.py" "$R/y3-sub43" > "$R/y3-sub43.recall.unique.tsv"
# introgression, rule (c) next to the step 07 rule (02-rulec.sh)
mkdir -p "$R/rulec"
scp -q "lambda01:$L/rulec/rulec.kept.tsv" "lambda01:$L/rulec/step07.kept.tsv" "lambda01:$L/rulec/rulec.ais.score.tsv" "lambda01:$L/rulec/step07.ais.score.tsv" \
  "lambda01:$L/rulec/rulec.dump.log" "lambda01:$L/logs/rulec.log" "$R/rulec/"
python3 -I "$PP/y78-summary.py" "$R" "$R/sub48"
python3 "$HERE/plot.py" "$R" "$HERE/sub48"
