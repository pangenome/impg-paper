#!/bin/bash
# Final calls (margin 0.1, bridge 5 kb, minimum 10 kb), a sensitivity grid over margin and minimum length, and the untangle timings.
set -euxo pipefail
source "$(dirname "$0")/config.sh"
cd $W
log "start tables"
python3 scripts/04-call.py untangle calls 0.1 5000 10000
# sensitivity: positive-control fraction per expected region and bp called elsewhere, per aligner
echo -e "margin\tmin_length\taligner\tAIS2_chrVI_fraction\tAIS2_chrVII_fraction\tAIS1_chrIV_fraction\tother_segments\tother_bp" > sensitivity.tsv
for M in 0.05 0.1 0.2; do
  for L in 5000 10000 20000; do
    D=sens/m$M.l$L
    python3 scripts/04-call.py untangle $D $M 5000 $L > $D.log
    for A in fastga wfmash; do
      F=$(awk -F'\t' -v a=$A '$1==a {printf "%s\t", $10}' $D/positive_control.tsv)
      # other calls: every kept segment that is not on an expected contig (AIS#2 chrVI, AIS#2 chrVII, AIS#1 chrIV)
      O=$(cat $D/segments.$A.*.tsv | awk -F'\t' '$12=="yes" && $1!="AIS#2#chrVI" && $1!="AIS#2#chrVII" && $1!="AIS#1#chrIV" {n++; b+=$4} END{printf "%d\t%d", n, b}')
      echo -e "$M\t$L\t$A\t$F$O" >> sensitivity.tsv
    done
  done
done
cat sensitivity.tsv
# timings from GNU time -v
echo -e "aligner\tstep\twall_s\tmax_rss_kb\texit" > timings.tsv
for A in fastga wfmash; do
  for F in untangle/$A/*.time; do
    S=$(basename $F .time)
    awk -F': ' -v a=$A -v s=$S '/Elapsed/ {n=split($2,t,":"); w=(n==3)?t[1]*3600+t[2]*60+t[3]:t[1]*60+t[2]} /Maximum resident/ {r=$2} /Exit status/ {e=$2} END{printf "%s\t%s\t%.2f\t%d\t%d\n", a, s, w, r, e}' $F >> timings.tsv
  done
done
cat timings.tsv
log "end tables"
