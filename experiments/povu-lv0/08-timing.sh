#!/usr/bin/env bash
# Wall time and peak memory, 3 runs each, of povu-vcf pr38 and topo (built by 07-topo-test.sh) and vg deconstruct -a, cores 0-31.
# Usage: 08-timing.sh   (on lambda01); writes runs/timing/summary.tsv, done-file runs/timing/done
set -euxo pipefail
P=/scratch/guarracino/tmp/impg-paper/povu-lv0; G=/scratch/guarracino/tmp/impg-paper/y176-hubs; O=$P/runs/timing; REF='S288C#0#chrV'
TIME=/gnu/store/3lmipky5pi3xvc2y37i1ck3g7rpymq9j-time-1.10/bin/time; VG=/gnu/store/vng7jnkcf3vyf9dz0ig4njpwbb13b024-vg-1.72.0/bin/vg
log() { echo "[$(date '+%F %T %Z')] $*" >&2; }
mkdir -p $O; rm -f $O/done $O/summary.tsv; log "start 08-timing"
for g in yeast12/control y176/control; do
  n=${g/\//-}; D=$G/${g%%/*}/fix-graphs/${g#*/}
  sed "s/^P\t$REF\t/P\tS288C_chrV\t/" $D/impg.gfa > $O/$n.ref.gfa
  for r in 1 2 3; do
    for v in pr38 topo vg; do
      log "$n $v run $r; load $(cut -d' ' -f1 /proc/loadavg)"
      if [ $v = vg ]; then $TIME -f '%e\t%M' -o $O/t taskset -c 0-31 $VG deconstruct -p S288C_chrV -a -t 32 $O/$n.ref.gfa > /dev/null
      else $TIME -f '%e\t%M' -o $O/t taskset -c 0-31 $P/target-driver-$v/release/povu-vcf $D/impg.gfa "$REF" > /dev/null; fi
      echo -e "$n\t$v\t$r\t$(cat $O/t)\tload $(cut -d' ' -f1 /proc/loadavg)" >> $O/summary.tsv
    done
  done
  rm $O/$n.ref.gfa
done
cat $O/summary.tsv >&2; log "end 08-timing"; touch $O/done
