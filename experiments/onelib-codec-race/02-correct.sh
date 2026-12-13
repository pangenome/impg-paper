#!/usr/bin/env bash
# Usage: 02-correct.sh VARIANT (a|b|c). PAFtoALN of VARIANT on the two yeast PAFs: 3 runs -T1 (reference), 80 runs -T8, 20 runs -T32.
# One TSV row per run: rc, wall, md5 of the sorted .1aln records (ONEview.b, lines ! and < dropped, as on 2026-12-04),
# md5 of the sorted ALNtoPAF.b -x -T1 round trip. Output $W/res/correct.VARIANT.tsv, failed runs keep their stderr.
set -euxo pipefail
v=$1; W=${W:-/scratch/guarracino/tmp/impg-paper/onelib-race}; B=$W/bin; IN=$W/in; R=$W/res/correct.$v; mkdir -p $R
export TMPDIR=$R/tmp; mkdir -p $TMPDIR
log() { echo "[$(date '+%F %T %Z')] $*"; }
log "start 02-correct variant $v on $(hostname), load $(cut -d' ' -f1-3 /proc/loadavg), PAFtoALN md5 $(md5sum < $B/PAFtoALN.$v)"
out=$W/res/correct.$v.tsv
echo -e "variant\thost\tcase\tthreads\trun\trc\twall_s\tmd5_1aln\tmd5_roundtrip\tstderr_last" > $out
for c in "aic_asg AIC_0 ASG_0" "y9 y9 y9"; do set -- $c; cs=$1
  for tn in 1:3 8:80 32:20; do t=${tn%%:*}; n=${tn#*:}; nf=0
    for r in $(seq 1 $n); do
      p=$R/$cs.T$t; cp $IN/$cs.paf $p.paf; rm -f $p.1aln; rc=0
      /usr/bin/time -f %e -o $p.time $B/PAFtoALN.$v -T$t $p $IN/$2.1gdb $IN/$3.1gdb 2> $p.err || rc=$?
      if [ $rc = 0 ]; then
        m1=$($B/ONEview.b $p.1aln | grep -v '^[!<]' | sort | md5sum | cut -c1-12)
        m2=$($B/ALNtoPAF.b -x -T1 $p.1aln | sort | md5sum | cut -c1-12); el=""
      else m1=NA; m2=NA; nf=$((nf+1)); el=$(awk '!/^Command/ {l=$0} END {gsub(/\t/, " ", l); print l}' $p.err); cp $p.err $R/fail.$cs.T$t.r$r.err; fi
      echo -e "$v\t$(hostname)\t$cs\t$t\t$r\t$rc\t$(tail -1 $p.time)\t$m1\t$m2\t$el" >> $out
    done
    log "variant $v case $cs -T$t: $nf failures of $n runs; distinct md5_1aln: $(awk -F'\t' -v c=$cs -v t=$t '$3==c && $4==t && $6==0 {print $8}' $out | sort | uniq -c | tr '\n' ' ')"
  done
done
log "end 02-correct variant $v"
