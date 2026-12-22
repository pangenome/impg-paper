#!/usr/bin/env bash
# 2026-12-22: 22-adaptive.py decided separately for q.bed and r0.sup, so the spanning recall of every two-step setting was too high. Rebuilds them all with one
# decision, checks 4 then 3 against the direct run (rows of both files), adds the rule span, scores.
# Usage: setsid nohup 29-rebuild.sh > $W/logs/rebuild.log 2>&1 &   (writes $W/logs/rebuild.{counts,check,done})
set -euxo pipefail
source "$(dirname "$0")/config.sh"
cd $W; rm -f logs/rebuild.done; trap 'echo "failed: exit $? at line $LINENO" > logs/rebuild.done' ERR
two() { python3 -I scripts/22-adaptive.py yeast/runs syng.$1 syng.$2 $3 syng.$4 $S/regions/regions.bed; python3 -I scripts/22-adaptive.py human/runs $1 $2 $3 $4 $CH/regions/bed.*.bed; rm -f yeast/eval/syng.$4.tsv; }
{ two w4.rule10 b.rule10 none adapt.none & two w4.rule10 b.rule10 half adapt.half & two w4.rule10 b.rule10 span adapt.span & two w4.rule10 w2.rule10 none adapt42 &
  two w5.rule10 w4.rule10 none adapt54 & two w5.rule10 b.rule10 none adapt53 & two w5.rule10 b.rule10 span adapt53.span & wait
  two adapt54 b.rule10 none adapt543 & two adapt.none w2.rule10 none adapt432 & wait; } > logs/rebuild.counts
# r0.sup by region and haplotype: refine stops listing further copies once every haplotype has a result (compute_support_sets)
key() { [ ${1##*/} = q.bed ] && sort $1 || awk -F'\t' '{split($1, a, "#"); print $4, a[1], a[2]}' $1 | sort -u; }
for p in yeast/runs/syng. human/runs/; do for f in q.bed r0.sup; do a=$(key ${p}adapt.none/$f | md5sum); b=$(key ${p}adaptrun/$f | md5sum); echo "$p $f ${a%% *} ${b%% *}"; [ "$a" = "$b" ]; done; done > logs/rebuild.check
scripts/07-score.sh > logs/07m.log 2>&1; scripts/18-human-halves.sh; echo 0 > logs/rebuild.done
