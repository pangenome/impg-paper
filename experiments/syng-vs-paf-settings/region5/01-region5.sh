#!/usr/bin/env bash
# PAF merge distance on the 5 regions of yeast235/05-region.sh (sub48, FastGA PAF), scored with ../03-truth.py and ../05-eval.py's rules.
# Usage: 01-region5.sh   (on lambda01; writes $R/summary.tsv)
set -euxo pipefail
source "$(dirname "$0")/../config.sh"
R=$W-region5; mkdir -p $R/runs
awk -F'\t' '{print $1 "\t" $2 "\t" $3 "\t" $4}' $Y/analysis/yeast12/region/candidates.bed > $R/regions.bed
{ printf 'name\tchrom\tstart\tend\n'; awk -F'\t' -v OFS='\t' '{print $4, $1, $2, $3}' $R/regions.bed; } > $R/windows.tsv
log "start: $(wc -l < $R/regions.bed) regions, PAF $PAF"
python3 -I $W/scripts/03-truth.py $R/windows.tsv $W/truth $R/truth.tsv 2> $R/truth.log
for d in 10k 15k 20k 25k 30k 40k; do
  taskset -c $CORES $IMPG query -a $PAF -i $IDX -b $R/regions.bed -d $d -o bed -t 8 -v 1 > $R/runs/$d.bed 2> $R/runs/$d.err
  taskset -c $CORES $IMPG refine -a $PAF -i $IDX -b $R/regions.bed -d $d --max-extension 0 --pansn-mode haplotype --support-output $R/runs/$d.sup -t 8 -v 1 > $R/runs/$d.tsv 2>> $R/runs/$d.err
  log "end -d $d"
done
python3 -I "$(dirname "$0")/02-score.py" $W/scripts $R $Y/ci-tmp/sub48/input/sub48.species.tsv > $R/summary.tsv
log "end"
