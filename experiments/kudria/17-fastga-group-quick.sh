#!/usr/bin/env bash
# Quick check of FASTGA with per-haplotype seed choice (branch fix/self-k-seeds, built in $W/dev) on octopus01:
#   pair (one target haplotype: the PAF must be byte-identical to 11's runs/pair.paf), near (S288C vs CR85+ABA),
#   onefile given twice and once, and their chrV versions; near twice for determinism. FastGA -pafx -T32 -f11.
# Usage: 17-fastga-group-quick.sh TAG. Output: $W/quick-TAG/NAME.{paf,time,log}, $W/res/17-quick-TAG.tsv; $W/quick-TAG.done at the end.
set -euxo pipefail
TAG=$1
W=/tmp/impg-paper/fastga-ctx
TIME=/gnu/store/3lmipky5pi3xvc2y37i1ck3g7rpymq9j-time-1.10/bin/time
B=$W/dev; export PATH=$B:$PATH
O=$W/quick-$TAG; rm -rf $O; mkdir -p $O/tmp
log() { echo "[$(TZ=MST7 date '+%F %T MST')] $*"; }
log "FASTGA $(git -C $B rev-parse HEAD), diff vs HEAD: $(git -C $B diff --stat | tail -1)"
run() { n=$1; shift; log "start $n: FastGA -v -pafx -T32 -f11 $*"
  (cd $W/fa && $TIME -v -o $O/$n.time $B/FastGA -v -pafx -T32 -f11 -P$O/tmp "$@" > $O/$n.paf 2> $O/$n.log)
  log "end $n: $(wc -l < $O/$n.paf) records, wall $(grep Elapsed $O/$n.time | awk '{print $NF}'), user $(grep 'User time' $O/$n.time | awk '{print $NF}') s, maxRSS $(grep Maximum $O/$n.time | awk '{print $NF}') KiB; $(grep -a 'haplotype group' $O/$n.log); $(tr '\r' '\n' < $O/$n.log | grep -a 'Total seeds' | head -1)"; }
run pair S288C.fa CR85.fa
run near S288C.fa CR85_ABA.fa
run near_rep S288C.fa CR85_ABA.fa
run onefile S288C_CR85.fa S288C_CR85.fa
run self1_onefile S288C_CR85.fa
run chrV_pair chrV_S288C.fa chrV_CR85.fa
run chrV_near chrV_S288C.fa chrV_CR85_ABA.fa
run chrV_onefile chrV_S288C_CR85.fa chrV_S288C_CR85.fa
run chrV_self1_onefile chrV_S288C_CR85.fa
if cmp $O/pair.paf $W/runs/pair.paf; then log "pair: byte-identical to the 9263a1f PAF"; else log "pair: DIFFERS from the 9263a1f PAF"; fi
if cmp $O/near.paf $O/near_rep.paf; then log "near: byte-identical across 2 runs"; else log "near: DIFFERS across 2 runs"; fi
for n in onefile self1_onefile chrV_onefile chrV_self1_onefile; do log "$n: $(awk -F'\t' '$1==$6 && $3==$8 && $4==$9' $O/$n.paf | wc -l) identity-diagonal records"; done
python3 -I $W/scripts/13-loss-all.py $O/frac.raw.tsv $(for n in pair near onefile self1_onefile chrV_pair chrV_near chrV_onefile chrV_self1_onefile; do echo $n=$O/$n.paf; done)
# chrV: rescale from the whole S288C#0 (12,242,942 bp) to S288C#0 chrV (583,092 bp)
awk -F'\t' -v OFS='\t' 'NR==1{print; next} $1~/^chrV_/{for(i=5;i<=7;i++) $i=sprintf("%.4f",$i*12242942/583092)} {print}' $O/frac.raw.tsv > $W/res/17-quick-$TAG.tsv
cut -f1,3- $W/res/17-quick-$TAG.tsv
touch $W/quick-$TAG.done
log done
