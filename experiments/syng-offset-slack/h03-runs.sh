#!/usr/bin/env bash
# Human runs on 40 CHM13 tiles (h02-tiles.py: 8 each unique, sd, vntr, alpha, hsat). SYNG with impg defaults except --syng-max-chain-gap 30000
# (seed filter 0.0005 kept, as the yeast11-cer runs); diag build first; main 600729c; feat at slack 0,1,2,4,8; impg main on the FastGA PAF and TPA.
set -euxo pipefail
export WIN=/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/syng-offset-slack/data/human-windows.tsv
source "$(dirname "$0")/config.sh"
H=$D/human; FA=$D/human5.fa; X=$W/idx/human5/human5.syng
log "start h03-runs"
python3 $S/h02-tiles.py $FA.fai $H/chm13v2.0_censat_v2.1.bed $H/chm13v2.0_SD.bed $H/chm13v2.0_RepeatMasker_4.1.2p1.2022Apr14.bed $WIN $W/tables/human-tiles.tsv
awk -F'\t' '{print $6}' $WIN | sort | uniq -c
[ -e $W/out/h_diag.done ] || SYNG_SLACK_DIAG=1 bash $S/query.sh h_diag $IMPG_DIAG $FA -a $X --syng-max-chain-gap $GAP
[ -e $W/out/h_main.done ] || bash $S/query.sh h_main $IMPG_MAIN $FA -a $X --syng-max-chain-gap $GAP
for n in $SLACKS; do
  [ -e $W/out/h_N$n.done ] || bash $S/query.sh h_N$n $IMPG_FEAT $FA -a $X --syng-max-chain-gap $GAP --syng-seed-offset-slack $n
done
for f in paf tpa; do
  [ -e $W/out/h_$f.done ] || bash $S/query.sh h_$f $IMPG_MAIN $FA -a $W/align/human5/$f/aln/alignments.$f -i $W/idx/human5/$f.impg
done
: > $W/out/h_identity.tsv
for p in h_main:h_N0 h_main:h_diag h_N0:h_N1 h_N0:h_N2 h_N0:h_N4 h_N0:h_N8; do
  a=${p%%:*}; b=${p#*:}; ndiff=0
  for i in $(awk -F'\t' '$5=="tile"{print NR-1}' $WIN); do cmp -s $W/out/$a/$i.bed $W/out/$b/$i.bed || ndiff=$((ndiff+1)); done
  echo -e "$a\t$b\ttiles_differing\t$ndiff\tsha_$a\t$(cat $W/out/$a/*.bed | sha256sum | cut -c1-16)\tsha_$b\t$(cat $W/out/$b/*.bed | sha256sum | cut -c1-16)" | tee -a $W/out/h_identity.tsv
done
python3 $S/score.py $WIN $FA.fai $S/human5.groups h_paf $W/tables/human.sweep.tsv $W/out h_main h_N0 h_N1 h_N2 h_N4 h_N8 h_paf h_tpa
python3 $S/compare.py $WIN $W/out h_paf h_tpa $W/tables/human.paf_vs_tpa.tsv 10
python3 $S/diag.py $WIN $W/out/h_diag $S/human5-diag.groups $W/tables/human-diag
log "start human syncmer dump"
[ -s $W/dump/human5.tsv ] || $W/syncmers 8 63 7 < $FA > $W/dump/human5.tsv
log "end human syncmer dump: $(wc -l < $W/dump/human5.tsv) syncmers"
awk -F'\t' -v OFS='\t' '{n=$4; sub(/_.*/, "", n); print "CHM13#0#"$1, $2, $3, n}' $H/chm13v2.0_censat_v2.1.bed > $W/tmp/chm13.censat.bed
awk -F'\t' -v OFS='\t' '{print "CHM13#0#"$1, $2, $3, "SD"}' $H/chm13v2.0_SD.bed > $W/tmp/chm13.SD.bed
awk -F'\t' -v OFS='\t' '$7=="Simple_repeat"||$7=="Low_complexity"||$7=="Satellite" {print "CHM13#0#"$1, $2, $3, $7}' $H/chm13v2.0_RepeatMasker_4.1.2p1.2022Apr14.bed > $W/tmp/chm13.RMtandem.bed
if [ -e $W/h05.pid ]; then while [ ! -e $W/h05-steps-gapped.done ]; do kill -0 $(cat $W/h05.pid) 2>/dev/null || { log "ERROR h05-steps-gapped exited without its done-file"; exit 1; }; sleep 30; done; fi
[ -s $W/tables/human5.steps.hist.tsv ] || python3 $S/steps.py $FA $W/dump/human5.tsv $W/tables/human5.steps $W/tmp/chm13.censat.bed:censat $W/tmp/chm13.SD.bed:SD $W/tmp/chm13.RMtandem.bed:RM_tandem
[ -s $W/tables/human5.gapped.tsv ] || python3 $S/gapped.py $WIN $W/out/h_diag $S/human5-diag.groups $W/dump/human5.tsv $W/tables/human5.gapped
log "end h03-runs"
