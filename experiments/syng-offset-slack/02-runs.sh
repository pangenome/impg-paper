#!/usr/bin/env bash
# Yeast runs on the 129 S288C#0 tiles, always --syng-max-chain-gap 30000 for SYNG.
# Alignments: the 2026-12-10 yeast11 FastGA run of experiments/yeast235 (impg ea6c6e2 align), written as PAF and as TPA from the same records.
# 1) diag: diag build, yeast11 index, per walk seed the contigs hit at offset slack 0,1,2,4,8 (SLACKDIAG lines in <tile>.err).
# 2) SYNG: main 600729c and feat at --syng-seed-offset-slack 0,1,2,4,8. cer_*: yeast11-cer index, defaults (as experiments/syng-chain-gap);
#    sp_*: yeast11 index, --syng-seed-drop-top-fraction 0 (as experiments/syng-species).
# 3) impg main on the PAF (y_paf, the truth) and on the TPA (y_tpa).
# 4) Identity: feat at slack 0 vs main, every tile BED byte by byte.
set -euxo pipefail
source "$(dirname "$0")/config.sh"
AL=$B/align/yeast11/fastga/none
log "start 02-runs"
sha256sum $AL/paf/aln/alignments.paf $AL/tpa/aln/alignments.tpa $AL/tpa/aln/alignments.tpa.idx | tee $W/logs/yeast-aln.sha256
mkdir -p $W/idx/yeast-aln
for f in paf tpa; do
  [ -s $W/idx/yeast-aln/$f.impg ] || python3 $S/timed.py $W/logs/aln-index.stats yeast_$f $W/logs/aln-index-yeast-$f.out $W/logs/aln-index-yeast-$f.err $IMPG_MAIN index -a $AL/$f/aln/alignments.$f -i $W/idx/yeast-aln/$f.impg -t 8
done
Y=$D/yeast11.fa; C=$D/yeast11-cer.fa
[ -e $W/out/diag.done ] || SYNG_SLACK_DIAG=1 bash $S/query.sh diag $IMPG_DIAG $Y -a $W/idx/yeast11/yeast11.syng --syng-seed-drop-top-fraction 0 --syng-max-chain-gap $GAP
[ -e $W/out/main_cer.done ] || bash $S/query.sh main_cer $IMPG_MAIN $C -a $W/idx/yeast11-cer/yeast11-cer.syng --syng-max-chain-gap $GAP
[ -e $W/out/main_sp.done ] || bash $S/query.sh main_sp $IMPG_MAIN $Y -a $W/idx/yeast11/yeast11.syng --syng-seed-drop-top-fraction 0 --syng-max-chain-gap $GAP
for n in $SLACKS; do
  [ -e $W/out/cer_N$n.done ] || bash $S/query.sh cer_N$n $IMPG_FEAT $C -a $W/idx/yeast11-cer/yeast11-cer.syng --syng-max-chain-gap $GAP --syng-seed-offset-slack $n
  [ -e $W/out/sp_N$n.done ] || bash $S/query.sh sp_N$n $IMPG_FEAT $Y -a $W/idx/yeast11/yeast11.syng --syng-seed-drop-top-fraction 0 --syng-max-chain-gap $GAP --syng-seed-offset-slack $n
done
for f in paf tpa; do
  [ -e $W/out/y_$f.done ] || bash $S/query.sh y_$f $IMPG_MAIN $Y -a $AL/$f/aln/alignments.$f -i $W/idx/yeast-aln/$f.impg
done
: > $W/out/identity.tsv
for p in main_cer:cer_N0 main_sp:sp_N0 main_sp:diag cer_N0:cer_N8 sp_N0:sp_N8; do
  a=${p%%:*}; b=${p#*:}; ndiff=0
  for i in $(awk -F'\t' '$5=="tile"{print NR-1}' $WIN); do cmp -s $W/out/$a/$i.bed $W/out/$b/$i.bed || ndiff=$((ndiff+1)); done
  echo -e "$a\t$b\ttiles_differing\t$ndiff\tsha_$a\t$(cat $W/out/$a/*.bed | sha256sum | cut -c1-16)\tsha_$b\t$(cat $W/out/$b/*.bed | sha256sum | cut -c1-16)" | tee -a $W/out/identity.tsv
done
log "end 02-runs"
