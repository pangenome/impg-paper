#!/usr/bin/env bash
# Scores every finished run. Yeast: syng-vs-paf-settings/05-eval.py unchanged (spanning, bp, off-chromosome bp) and 08-yeast-copies.py.
# Human: syng-cap-human/05-eval.py unchanged (spanning, bp vs the PAF, copies of 5 genes) and 05-human-split.py (off-target split).
# The runs of syng-missing-pairs and syng-cap-human are linked under $W/{yeast,human}/runs, read only. Writes $W/tables/. Usage: 07-score.sh
set -euxo pipefail
source "$(dirname "$0")/config.sh"
mkdir -p $W/tables $W/yeast/eval; H=$W/human; YD=$W/yeast; M=$Y/ci-tmp/syng-missing-pairs/runs
lnk() { [ -e $2 ] || ln -s $1 $2; }
lnk $S/regions $YD/regions; lnk $CH/regions $H/regions; lnk $CH/copies $H/copies; lnk $GH $W/genotype-human
for p in base:main fix:a walk3:b fix3:ab fix3cap3:ab.cap3; do for x in "" .done; do lnk $M/syng.${p%:*}$x $YD/runs/syng.${p#*:}$x; done; done
for p in paf:paf main.default:main fix3.default:ab fix3.cap3:ab.cap3 fix3.cap20:ab.cap20; do for x in "" .done; do lnk $CH/runs/${p%:*}$x $H/runs/${p#*:}$x; done; done
yt=$(cd $YD/runs; ls -d *.done | sed 's/\.done$//'); ht=$(cd $H/runs; ls -d *.done | sed 's/\.done$//')
ys=$(echo $yt | tr ' ' '\n' | grep -v '^syng\.time'); hs=$(echo $ht | tr ' ' '\n' | grep -v '^time')   # time.* runs repeat a setting for its run time
export S YD SPECIES
echo $ys | tr ' ' '\n' | xargs -P 12 -I{} bash -c '[ -s $YD/eval/{}.tsv ] || { python3 -I $S/scripts/05-eval.py $YD $SPECIES $YD/eval/{}.tmp {} 2> $YD/eval/{}.log && mv $YD/eval/{}.tmp $YD/eval/{}.tsv; }'
{ head -1 $YD/eval/syng.main.tsv; for r in $ys; do grep -v '^setting' $YD/eval/$r.tsv | cut -f1-; done; } | cut -f1,6- > $W/tables/yeast.metrics.tsv
python3 -I $W/scripts/08-yeast-copies.py $YD $S $SPECIES $W/tables/yeast.copies.tsv $ys
python3 -I $CH/scripts/05-eval.py $H $W/tables $hs
[ ! -s $H/off/done ] || python3 -I $W/scripts/05-human-split.py $H $CH $W/tables/human.split.tsv $hs
cd $W/tables; mv metrics.tsv human.metrics.tsv; mv copies.tsv human.copies.tsv; mv copies.hap.tsv.gz human.copies.hap.tsv.gz; mv regions.tsv.gz human.regions.tsv.gz
{ printf 'set\tsetting\tstep\twall_s\tuser_s\tmax_rss_kib\n'
  for r in $yt; do for s in query refine0; do printf "yeast\t$r\t$s\t%s\n" "$(cat $YD/runs/$r/$s.time)"; done; done
  for r in $ht; do awk -F'\t' -v r=$r -v OFS='\t' '{w[$2] += $3; u[$2] += $4; if ($5 > m[$2]) m[$2] = $5} END {for (s in w) print "human", r, s, w[s], u[s], m[s]}' $H/runs/$r/time.tsv | sort; done; } > runtime.tsv
md5sum $YD/runs/*/q.bed $H/runs/*/q.bed > $W/tables/qbed.md5   # a time.* run must equal the run it repeats
log "end score"
