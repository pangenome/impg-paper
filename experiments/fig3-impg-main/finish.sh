#!/usr/bin/env bash
# After partition.sh and run.sh on octopus07: copy their tables into experiments/figures/data/yeast12nd, the only copy and the
# folder that plot_figures.py reads, then draw all figures into OUT. STEPS: what ran in W. part (partition.sh): Fig. 3b.
# laced (run.sh): Fig. 3c, laced graph of wfmash giant:0.99, and results/laced.sets.tsv, the laced graphs of the 4 PAF sets.
# chrV (run.sh, then strict-vcfbub.sh): impg row of Fig. 3c, and Fig. 3d. Fig. 3e comes from yeast235/05-region.sh.
# Usage: [STEPS='part laced chrV'] finish.sh W OUT   (on the laptop; W = the output folder on octopus07)
set -euxo pipefail
W=$1; OUT=$2; STEPS=${STEPS:-part laced chrV}
H=$(cd "$(dirname "$0")" && pwd); Y=$H/../figures/data/yeast12nd; G=wfmash.giant_0.99.paf; L=$H/results/laced.sets.tsv
echo "[$(date '+%F %T %Z')] start finish.sh: octopus07:$W, steps $STEPS, tables into $Y, figures into $OUT"
want() { [[ " $STEPS " == *" $1 "* ]]; }
get() { rsync -aic "octopus07:$W/$1" "$2"; }   # prints the files whose content changed
if want part; then for s in wfmash.none.paf wfmash.tree_5_2_0.05.paf $G; do for f in partitions.bed partition.stats.tsv; do get part/out/$s/$f "$Y/graph/$s/"; done; done; fi
if want laced; then
  get out/$G/laced.check.tsv "$Y/graph/$G/"; for t in windows haplotypes; do get out/$G/laced.$t.tsv "$Y/graph/var/"; done
  touch "$L"; ssh octopus07 cat "$W/out/laced.sets.tsv" | awk -F'\t' 'NR == FNR {n[$1, $2] = 1; print; next} !(($1, $2) in n)' - "$L" > "$L.tmp"; mv "$L.tmp" "$L"   # the rows of another distance stay
fi
if want chrV; then for t in windows haplotypes; do get out/impg.$t.tsv "$Y/graph/var/"; done; get out/strict-vcfbub/strict.tsv "$Y/graph/chrV/strict/"; fi
mkdir -p "$OUT"; SOURCE_DATE_EPOCH=0 python3 "$H/../figures/plot_figures.py" "$Y" "$OUT" 2> "$OUT/plot.log"
grep 'Fig. 3' "$OUT/plot.log"
echo "[$(date '+%F %T %Z')] end finish.sh"
