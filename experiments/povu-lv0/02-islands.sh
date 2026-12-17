#!/usr/bin/env bash
# Prototype of the island filter (lv0probe LV0_D, LV0_W): longest rebuilt LV=0 site per graph and parameter pair.
# Usage: 02-islands.sh   (on lambda01); writes runs/islands/<graph>.D<d>.W<w>/ and runs/islands.grid.${TAG:-0}.tsv
set -euxo pipefail
P=/scratch/guarracino/tmp/impg-paper/povu-lv0; G=/scratch/guarracino/tmp/impg-paper/y176-hubs
log() { echo "[$(date '+%F %T %Z')] $*" >&2; }
echo -e "graph\tD\tW\tF\tA\tG\tcandidates\tlv0_sites\tlongest_lv0_bp\tstart_bp\tend_bp" > $P/runs/islands.grid.${TAG:-0}.tsv
for g in y176/control y176/repeat-max-1 yeast12/control; do
  for dw in ${GRID:-0:0:0 1000:50:0 1000:200:0 1000:1000:0 10000:200:0}; do
    IFS=: read d w f a og <<< "$dw"; a=${a:-0}; og=${og:-0}; o=$P/runs/islands/${g/\//-}.D$d.W$w.F$f.A$a.G$og; mkdir -p $o; log "graph $g D=$d W=$w F=$f A=$a G=$og"
    LV0_D=$d LV0_W=$w LV0_F=$f LV0_A=$a LV0_G=$og taskset -c 0-31 $P/target-probe/release/lv0probe $G/${g%%/*}/fix-graphs/${g#*/}/impg.gfa 'S288C#0#chrV' > $o/cands.tsv 2> $o/probe.log
    cp $P/runs/${g/\//-}/ref_steps.txt $o/
    python3 $P/src/analyze.py $o/cands.tsv $o/ref_steps.txt $G/${g%%/*}/fix-graphs/${g#*/}/impg.vcf $o/out 2> $o/analyze.log
    echo -e "$g\t$d\t$w\t$f\t$a\t$og\t$(($(wc -l < $o/cands.tsv) - 1))\t$(sed -n 2p $o/out.drop_long.tsv | cut -f4-7)" >> $P/runs/islands.grid.${TAG:-0}.tsv
  done
done
column -t $P/runs/islands.grid.${TAG:-0}.tsv >&2; log end
