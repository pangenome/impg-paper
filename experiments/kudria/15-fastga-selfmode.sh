#!/usr/bin/env bash
# FastGA has a true self mode only with ONE genome argument (FastGA.c: SELF = (argc == 2)); there the merge skips the query k-mer's own entry.
# fastga-rs (orchestrator.rs) always passes the file twice (query and target), so all-vs-all runs in two-genome mode, where every k-mer's
# longest match is itself and only exact k-mer copies become seeds. Test: the 11 one-file cases with one argument, at k40 and k16.
# FASTGA 9263a1f built by 11, octopus01, FastGA -pafx -T32 -f11. Output: $W/res/15-selfmode*.tsv; $W/self.done at the end.
set -euxo pipefail
W=/tmp/impg-paper/fastga-ctx
TIME=/gnu/store/3lmipky5pi3xvc2y37i1ck3g7rpymq9j-time-1.10/bin/time
T=32
B=$W/FASTGA; export PATH=$B:$PATH
log() { echo "[$(TZ=MST7 date '+%F %T MST')] $*"; }
log "FASTGA $(git -C $B rev-parse HEAD)"
run() { n=$1; d=$2; shift 2; log "start $n in $d: FastGA -pafx -T$T -f11 $*"
  (cd $d && $TIME -v -o $W/runs/$n.time $B/FastGA -pafx -T$T -f11 -P$W/tmp "$@" > $W/runs/$n.paf 2> $W/runs/$n.log)
  log "end $n: $(wc -l < $W/runs/$n.paf) records, wall $(grep Elapsed $W/runs/$n.time | awk '{print $NF}'), maxRSS $(grep Maximum $W/runs/$n.time | awk '{print $NF}') KiB"; }
run self1_onefile $W/fa S288C_CR85.fa
run self1_chrV_onefile $W/fa chrV_S288C_CR85.fa
run self1_yeast11 $W/fa yeast11.fa
run self1_k16_onefile $W/k16 S288C_CR85.1gdb
run self1_chrV_k16_onefile $W/k16 chrV_S288C_CR85.1gdb
run self1_k16_yeast11 $W/k16 yeast11.1gdb
L="onefile self1_onefile self1_k16_onefile k40_yeast11 self1_yeast11 self1_k16_yeast11"
python3 -I $W/scripts/13-loss-all.py $W/res/15-selfmode.tsv $(for n in $L; do echo $n=$W/runs/$n.paf; done)
C="chrV_onefile self1_chrV_onefile self1_chrV_k16_onefile"
python3 -I $W/scripts/13-loss-all.py $W/res/15-selfmode-chrV.raw.tsv $(for n in $C; do echo $n=$W/runs/$n.paf; done)
awk -F'\t' -v OFS='\t' 'NR==1{print; next} {for(i=5;i<=7;i++) $i=sprintf("%.4f",$i*12242942/583092); print}' $W/res/15-selfmode-chrV.raw.tsv > $W/res/15-selfmode-chrV.tsv
( echo -e "run\twall\tuser_s\tsys_s\tmaxrss_kib"
  for n in $L $C; do f=$W/runs/$n.time; echo -e "$n\t$(grep Elapsed $f | awk '{print $NF}')\t$(grep 'User time' $f | awk '{print $NF}')\t$(grep 'System time' $f | awk '{print $NF}')\t$(grep Maximum $f | awk '{print $NF}')"; done ) > $W/res/15-selfmode.time.tsv
for n in $L $C; do log "$n: $(awk -F'\t' '$1==$6 && $3==$8 && $4==$9' $W/runs/$n.paf | wc -l) identity-diagonal records"; done
cat $W/res/15-selfmode.tsv $W/res/15-selfmode-chrV.tsv $W/res/15-selfmode.time.tsv
touch $W/self.done
log done
