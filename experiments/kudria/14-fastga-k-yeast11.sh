#!/usr/bin/env bash
# Follow-up of 11-fastga-mechanism.sh: does a shorter index k-mer (cap on the adaptive seed length) also fix the one-file cases and yeast11 all-vs-all,
# and what does it do to the S. cerevisiae alignments? FASTGA 9263a1f built by 11, octopus01, FastGA -pafx -T32 -f11.
# Runs: k16 S288C_CR85 vs itself; chrV pair/near/onefile at k16; yeast11 vs itself at k40, k20, k16.
# Fractions for every haplotype with 13-loss-all.py, for these runs and the 11 runs. Output: $W/res/14-*.tsv; $W/k.done at the end.
set -euxo pipefail
W=/tmp/impg-paper/fastga-ctx
TIME=/gnu/store/3lmipky5pi3xvc2y37i1ck3g7rpymq9j-time-1.10/bin/time
T=32
B=$W/FASTGA; export PATH=$B:$PATH
log() { echo "[$(TZ=MST7 date '+%F %T MST')] $*"; }
log "FASTGA $(git -C $B rev-parse HEAD)"
F=$W/fa
cp /tmp/impg-paper/kudria/ctx/fa/yeast11.fa $F/yeast11.fa
log "yeast11.fa: $(grep -c '>' $F/yeast11.fa) sequences"
run() { n=$1; d=$2; shift 2; log "start $n in $d: FastGA -pafx -T$T -f11 $*"
  (cd $d && $TIME -v -o $W/runs/$n.time $B/FastGA -pafx -T$T -f11 -P$W/tmp "$@" > $W/runs/$n.paf 2> $W/runs/$n.log)
  log "end $n: $(wc -l < $W/runs/$n.paf) records, wall $(grep Elapsed $W/runs/$n.time | awk '{print $NF}'), maxRSS $(grep Maximum $W/runs/$n.time | awk '{print $NF}') KiB"; }
# idx K FILE...: FAtoGDB + GIXmake -kK for each FILE in $W/kK, timed (index time is part of the cost)
idx() { k=$1; shift; d=$W/k$k; mkdir -p $d
  for s in "$@"; do cp $F/$s.fa $d/; log "index $s k=$k"
    (cd $d && $B/FAtoGDB $s.fa && $TIME -v -o $W/runs/idx_k${k}_$s.time $B/GIXmake -T$T -P$W/tmp -k$k $s.1gdb) >> $d/index.log 2>&1
    log "indexed $s k=$k: wall $(grep Elapsed $W/runs/idx_k${k}_$s.time | awk '{print $NF}')"; done; }
idx 16 S288C_CR85 chrV_S288C chrV_CR85 chrV_CR85_ABA chrV_S288C_CR85 yeast11
idx 20 yeast11
idx 40 yeast11
run k16_onefile $W/k16 S288C_CR85.1gdb S288C_CR85.1gdb
run chrV_k16_pair $W/k16 chrV_S288C.1gdb chrV_CR85.1gdb
run chrV_k16_near $W/k16 chrV_S288C.1gdb chrV_CR85_ABA.1gdb
run chrV_k16_onefile $W/k16 chrV_S288C_CR85.1gdb chrV_S288C_CR85.1gdb
for k in 40 20 16; do run k${k}_yeast11 $W/k$k yeast11.1gdb yeast11.1gdb; done
L="pair onefile near k40_near k32_near k24_near k20_near k16_near k16_onefile k40_yeast11 k20_yeast11 k16_yeast11"
python3 -I $W/scripts/13-loss-all.py $W/res/14-k.tsv $(for n in $L; do echo $n=$W/runs/$n.paf; done)
C="chrV_pair chrV_onefile chrV_near chrV_k16_pair chrV_k16_near chrV_k16_onefile"
python3 -I $W/scripts/13-loss-all.py $W/res/14-chrV.raw.tsv $(for n in $C; do echo $n=$W/runs/$n.paf; done)
# chrV: rescale from the whole S288C#0 (12,242,942 bp) to S288C#0 chrV (583,092 bp)
awk -F'\t' -v OFS='\t' 'NR==1{print; next} {for(i=5;i<=7;i++) $i=sprintf("%.4f",$i*12242942/583092); print}' $W/res/14-chrV.raw.tsv > $W/res/14-chrV.tsv
( echo -e "run\twall\tuser_s\tsys_s\tmaxrss_kib"
  for n in $L $C $(cd $W/runs && ls idx_*.time | sed 's/.time$//'); do f=$W/runs/$n.time; echo -e "$n\t$(grep Elapsed $f | awk '{print $NF}')\t$(grep 'User time' $f | awk '{print $NF}')\t$(grep 'System time' $f | awk '{print $NF}')\t$(grep Maximum $f | awk '{print $NF}')"; done ) > $W/res/14-k.time.tsv
cat $W/res/14-k.tsv $W/res/14-chrV.tsv $W/res/14-k.time.tsv
touch $W/k.done
log done
