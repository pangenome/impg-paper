#!/usr/bin/env bash
# FastGA (the binary impg 2c123bf runs), called directly with -pafx -f11, S288C#0 against S. kudriavzevii in growing input contexts,
# to find whether the low S288C#0-to-S. kudriavzevii coverage of yeast11 all-vs-all comes from FastGA itself or from impg/sweepga.
# Output: $W/ctx/NAME.paf, NAME.time; then 08-loss.py table $W/res/09-fastga-context.tsv. $W/ctx.done at the end.
set -euxo pipefail
W=/tmp/impg-paper/kudria
BIN=/tmp/impg-paper/impg-2c123bf/xdg-cache/sweepga/0.2.0_f0a0a2b9a_we623b062
TIME=/gnu/store/3lmipky5pi3xvc2y37i1ck3g7rpymq9j-time-1.10/bin/time
Y=/tmp/impg-paper/sweepga-filter/input/yeast11.fa
log() { echo "[$(TZ=MST7 date '+%F %T MST')] $*"; }
C=$W/ctx; rm -rf $C; mkdir -p $C/fa
cp $W/fa/S288C.fa $C/fa/S288C.fa; cp $W/fa/CR85.fa $C/fa/CR85.fa
cat $W/fa/CR85.fa $W/fa/IFO1802.fa $W/fa/ZP591.fa > $C/fa/kud3.fa
awk '/^>/{k=index($0,">S288C#0#")!=1} k' $Y > $C/fa/other10.fa
cat $W/fa/S288C.fa $W/fa/CR85.fa > $C/fa/S288C_CR85.fa
cp $Y $C/fa/yeast11.fa
for f in $C/fa/*.fa; do log "$(basename $f): $(grep -c '>' $f) sequences"; done
run() { n=$1; shift; log "start $n: FastGA -pafx -T48 -f11 $*"
  (cd $C/fa && $TIME -v -o $C/$n.time $BIN/FastGA -pafx -T48 -f11 -P$C "$@" > $C/$n.paf 2> $C/$n.log)
  log "end $n: $(wc -l < $C/$n.paf) records, $(grep Elapsed $C/$n.time | awk '{print $NF}')"; }
run pair_f11 S288C.fa CR85.fa
run S288C_vs_kud3 S288C.fa kud3.fa
run S288C_vs_other10 S288C.fa other10.fa
run self_S288C_CR85 S288C_CR85.fa S288C_CR85.fa
run self_yeast11 yeast11.fa yeast11.fa
python3 -I $W/scripts/08-loss.py $W/res/09-fastga-context.tsv $(for n in pair_f11 S288C_vs_kud3 S288C_vs_other10 self_S288C_CR85 self_yeast11; do echo $n=$C/$n.paf; done)
touch $W/ctx.done
log done
