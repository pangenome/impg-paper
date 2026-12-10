#!/usr/bin/env bash
# FASTGA with the -H option (per-haplotype seeds; branch fix/self-k-seeds in $W/dev) against FASTGA 9263a1f ($W/FASTGA), octopus01, -pafx -T32 -f11.
# Without -H the PAF must be byte-identical to 9263a1f: checked on chrV and whole-genome cases and on yeast11, file given twice and once.
# With -H: fractions (13-loss-all.py) and the same cases. Output: $W/quickH/NAME.{paf,time,log}, $W/res/20-*.tsv; $W/quickH.done at the end.
set -euxo pipefail
W=/tmp/impg-paper/fastga-ctx
TIME=/gnu/store/3lmipky5pi3xvc2y37i1ck3g7rpymq9j-time-1.10/bin/time
O=$W/quickH; rm -rf $O; mkdir -p $O/tmp
log() { echo "[$(TZ=MST7 date '+%F %T MST')] $*"; }
log "old FASTGA $(git -C $W/FASTGA rev-parse HEAD); new $(git -C $W/dev rev-parse HEAD) + $(git -C $W/dev diff --stat | tail -1); load $(cut -d' ' -f1-3 /proc/loadavg) of $(nproc)"
# run NAME BUILDDIR FLAGS FILES...
run() { local n=$1 b=$2 fl=$3; shift 3; log "start $n: $b/FastGA $fl -pafx -T32 -f11 $*"
  (cd $W/fa && PATH=$b:$PATH $TIME -v -o $O/$n.time $b/FastGA $fl -pafx -T32 -f11 -P$O/tmp "$@" > $O/$n.paf 2> $O/$n.log)
  log "end $n: $(wc -l < $O/$n.paf) records, md5 $(md5sum < $O/$n.paf | cut -c1-32), wall $(grep Elapsed $O/$n.time | awk '{print $NF}'), user $(grep 'User time' $O/$n.time | awk '{print $NF}') s, maxRSS $(grep Maximum $O/$n.time | awk '{print $NF}') KiB"; }
CASES="pair:S288C.fa:CR85.fa near:S288C.fa:CR85_ABA.fa onefile:S288C_CR85.fa:S288C_CR85.fa self1:S288C_CR85.fa chrV_pair:chrV_S288C.fa:chrV_CR85.fa chrV_near:chrV_S288C.fa:chrV_CR85_ABA.fa chrV_onefile:chrV_S288C_CR85.fa:chrV_S288C_CR85.fa chrV_self1:chrV_S288C_CR85.fa y11_twoarg:yeast11.fa:yeast11.fa y11_self1:yeast11.fa"
for c in $CASES; do n=${c%%:*}; f=$(echo ${c#*:} | tr ':' ' ')
  run old_$n $W/FASTGA "" $f
  run new_$n $W/dev "" $f
  if cmp $O/old_$n.paf $O/new_$n.paf; then log "$n: without -H byte-identical to 9263a1f"; else log "$n: without -H DIFFERS from 9263a1f"; fi
  run H_$n $W/dev -H $f
done
python3 -I $W/scripts/13-loss-all.py $W/res/20-quickH.raw.tsv $(for c in $CASES; do n=${c%%:*}; echo old_$n=$O/old_$n.paf H_$n=$O/H_$n.paf; done)
awk -F'\t' -v OFS='\t' 'NR==1{print; next} $1~/_chrV_/{for(i=5;i<=7;i++) $i=sprintf("%.4f",$i*12242942/583092)} {print}' $W/res/20-quickH.raw.tsv > $W/res/20-quickH.tsv
( echo -e "run\twall\tuser_s\tsys_s\tmaxrss_kib"
  for f in $O/*.time; do n=$(basename $f .time); echo -e "$n\t$(grep Elapsed $f | awk '{print $NF}')\t$(grep 'User time' $f | awk '{print $NF}')\t$(grep 'System time' $f | awk '{print $NF}')\t$(grep Maximum $f | awk '{print $NF}')"; done ) > $W/res/20-quickH.time.tsv
touch $W/quickH.done
log done
