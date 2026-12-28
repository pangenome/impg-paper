#!/usr/bin/env bash
# Scores the runs of 02-yeast.sh with experiments/syng-vs-paf-settings/05-eval.py, unchanged, compares them two by two (04-compare.py), sorts the errors (05-weak.py)
# and counts the homologs by place, also with the alignments of minimap2 asm5 and of wfmash (05-place.py, alignments of experiments/syng-vs-paf-settings/review/r02-align.sh).
# Usage: 03-score.sh   (lambda01, writes $W/tables/{metrics,compare,weak,place}.tsv and $W/homologs.tsv)
set -euxo pipefail
source "$(dirname "$0")/config.sh"
R=$W/runs; O=$Y/ci-tmp/supp-correctness-cost/runs; A=$Y/ci-tmp/syng-vs-paf-settings-review/aln; mkdir -p $W/tables; ln -sfn $S/regions $W/regions   # O: runs of impg a5e607e
py() { taskset -c $CORES nice -n 10 python3 -I "$@"; }
py $S/scripts/05-eval.py $W $SPECIES $W/tables/metrics.tsv $(cd $R; ls -d *.done | sed 's/\.done$//') 2> $W/logs/eval.log
py "$(dirname "$0")/04-compare.py" $S $SPECIES $W/tables/compare.tsv \
  "FastGA, -d 10k, a5e607e" $O/paf.d10k "FastGA, -d 10k" $R/paf.d10k \
  "SYNG, gap 30000, -d 10k, a5e607e" $O/syng.g30000.d10k "SYNG, gap 30000, -d 10k" $R/syng.g30000.d10k \
  "FastGA, -d 10k" $R/paf.d10k "FastGA, -d 25k" $R/paf.d25k \
  "FastGA without filter, -d 10k" $R/paf.raw.d10k "FastGA without filter, -d 25k" $R/paf.raw.d25k \
  "SYNG, gap 30000, -d 10k" $R/syng.g30000.d10k "SYNG, gap 30000, -d 25k" $R/syng.g30000.d25k \
  "SYNG, default gap 50000, -d 25k" $R/syng.g50000.d25k "SYNG, gap 30000, -d 25k" $R/syng.g30000.d25k \
  "FastGA, -d 25k" $R/paf.d25k "FastGA with only the 1:1 filter, -d 25k" $R/paf.only1to1.d25k \
  "FastGA, -d 25k" $R/paf.d25k "FastGA with only the scaffold filter, -d 25k" $R/paf.onlyscaffold.d25k \
  "FastGA, -d 25k" $R/paf.d25k "FastGA without filter, -d 25k" $R/paf.raw.d25k 2> $W/logs/compare.log
py "$(dirname "$0")/05-weak.py" $S $W $SPECIES $W/tables/weak.tsv paf.d25k=${PAFS[paf]} paf.raw.d25k=${PAFS[paf.raw]} syng.g30000.d25k syng.g50000.d25k
py "$(dirname "$0")/05-place.py" $S $W $SPECIES $W/tables/place.tsv "minimap2 asm20=$S/truth" "minimap2 asm5=$A/asm5" "wfmash=$A/wfmash" 2> $W/logs/place.log
log "done: $(wc -l < $W/tables/metrics.tsv) rows of metrics, $(wc -l < $W/tables/compare.tsv) of compare, $(wc -l < $W/tables/place.tsv) of place"
