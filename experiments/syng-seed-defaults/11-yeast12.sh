#!/usr/bin/env bash
# Small data first: the 7,191 S288C#0 regions on yeast12 (12 haplotypes; S288C#0 is the same sequence as in sub48). SYNG index, minimap2 truth and
# scores as syng-vs-paf-settings 01-build.sh, 03-truth.py, 05-eval.py; only the haplotype counts in their asserts change (47 -> 11, 42 -> 6).
# Usage: 11-yeast12.sh   (writes $W/yeast12/ and $W/tables/yeast12.metrics.tsv)
set -euxo pipefail
source "$(dirname "$0")/config.sh"
export YD=$W/yeast12 FA=$Y/input/yeast12.fa IDX=$W/yeast12/yeast12.syng
MM2=/home/guarracino/miniconda3/envs/herro/bin/minimap2; mkdir -p $YD/{runs,truth,regions,eval,scripts} $W/tables; cd $YD
cmp <(samtools faidx $FA $(cut -f1 $S/hap/S288C#0.fa.fai 2>/dev/null || cat $S/hap/ref.contigs.txt)) $S/hap/S288C#0.fa
[ -s $IDX.1gbwt ] || taskset -c $CORES $BASE syng -f $FA -o $IDX -t 16 -v 1 > build.log 2>&1
for h in $(cut -f1 $Y/input/yeast12.species.tsv | grep -vx 'S288C#0'); do
  samtools faidx $FA $(cut -f1 $FA.fai | grep "^$h#") > h.fa; taskset -c $CORES $MM2 -x asm20 -c -t 16 h.fa $S/hap/S288C#0.fa > truth/$h.paf 2> truth/$h.log
done
cp $S/scripts/svp.py scripts/; sed 's/len(haps) == 47/len(haps) == 11/' $S/scripts/03-truth.py > scripts/03-truth.py
sed 's/== 42 and len(hapset) == 47/== 6 and len(hapset) == 11/' $S/scripts/05-eval.py > scripts/05-eval.py
cp $S/regions/regions.{bed,tsv} regions/
grep -n "win_tsv" $S/scripts/03-truth.py
python3 -I scripts/03-truth.py regions/regions.tsv truth regions/truth.tsv 2> truth.log
while read -r lab bin rest; do $W/scripts/02-yeast-run.sh $lab $bin 8 $rest > $W/logs/run.yeast12.$lab.log 2>&1; done <<'L'
main BASE
a FIX
b BASE --syng-seed-walk-anchors 3
ab FIX --syng-seed-walk-anchors 3
ab.ratio10 RATIO --syng-seed-walk-anchors 3 --syng-min-chain-ratio 0.1
ab.ratio20 RATIO --syng-seed-walk-anchors 3 --syng-min-chain-ratio 0.2
L
python3 -I scripts/05-eval.py $YD $Y/input/yeast12.species.tsv eval/all.tsv $(cd runs; ls -d *.done | sed 's/\.done$//') 2> eval.log
cut -f1,6- eval/all.tsv > $W/tables/yeast12.metrics.tsv; log "end yeast12"; echo 0 > done
