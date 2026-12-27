#!/usr/bin/env bash
# Scores the runs of 02-yeast.sh with experiments/syng-vs-paf-settings/05-eval.py, unchanged, compares them with the older runs (04-compare.py), sorts the errors (05-weak.py)
# and counts the homologs by place, also with the alignments of minimap2 asm5 and of wfmash (05-place.py, alignments of experiments/syng-vs-paf-settings/review/r02-align.sh).
# Names with .seq take the haplotypes from rs.sup (refine that counts sequences). Usage: 03-score.sh   (lambda01, writes $W/tables/{metrics,compare,weak,place}.tsv)
set -euxo pipefail
source "$(dirname "$0")/config.sh"
R=$W/runs; mkdir -p $W/tables; ln -sfn $S/regions $W/regions
for n in paf syng.g50000 syng.g30000; do d=$R/$n.seq.d10k; mkdir -p $d; ln -sf $R/$n.d10k/q.bed $d/q.bed; ln -sf $R/$n.d10k/rs.sup $d/r0.sup; cp $R/$n.d10k.done $d.done; done
python3 -I $S/scripts/05-eval.py $W $SPECIES $W/tables/metrics.tsv $(cd $R; ls -d *.done | sed 's/\.done$//') 2> $W/logs/eval.log
D=$Y/ci-tmp/syng-seed-defaults/yeast/runs
python3 -I "$(dirname "$0")/04-compare.py" $S $SPECIES $W/tables/compare.tsv \
  "FastGA, a5e607e" $R/paf.d10k "FastGA, 9d150ec" $S/runs/paf.d10k \
  "SYNG with gap 30000, a5e607e" $R/syng.g30000.d10k "SYNG, prototype (9042ca6 and offline join)" $D/syng.adapt432 \
  "SYNG with gap 30000, a5e607e" $R/syng.g30000.d10k "SYNG with gap 30000, 7c5922d (PR 470)" $D/syng.pr432 \
  "SYNG, default gap 50000" $R/syng.g50000.d10k "SYNG with gap 30000, a5e607e" $R/syng.g30000.d10k \
  "FastGA, refine counts haplotypes" $R/paf.d10k "FastGA, refine counts sequences" $R/paf.seq.d10k \
  "SYNG, refine counts haplotypes" $R/syng.g50000.d10k "SYNG, refine counts sequences" $R/syng.g50000.seq.d10k 2> $W/logs/compare.log
python3 -I "$(dirname "$0")/05-weak.py" $S $W $SPECIES $PAF $W/tables/weak.tsv paf.d10k syng.g50000.d10k
A=$Y/ci-tmp/syng-vs-paf-settings-review/aln
python3 -I "$(dirname "$0")/05-place.py" $S $W $SPECIES $W/tables/place.tsv "minimap2 asm20=$S/truth" "minimap2 asm5=$A/asm5" "wfmash=$A/wfmash" 2> $W/logs/place.log
log "done: $(wc -l < $W/tables/metrics.tsv) rows of metrics, $(wc -l < $W/tables/compare.tsv) of compare"
