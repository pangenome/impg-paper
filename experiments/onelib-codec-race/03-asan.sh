#!/usr/bin/env bash
# AddressSanitizer: PAFtoALN.asan.c 20 runs -T8 on each PAF, PAFtoALN.asan.a 20 runs as a positive control,
# and the reproducer with ONEcode b06bbf5 (o1), PR #7 head d4aa3e4 (o2), ae38ddc (o3), 20 runs each.
set -euxo pipefail
W=${W:-/scratch/guarracino/tmp/impg-paper/onelib-race}; B=$W/bin; IN=$W/in; R=$W/res/san; mkdir -p $R
export TMPDIR=$R/tmp; mkdir -p $TMPDIR
log() { echo "[$(date '+%F %T %Z')] $*"; }
log "start 03-asan on $(hostname)"
out=$W/res/asan.tsv; echo -e "binary\tcase\tthreads\trun\trc\tasan_errors\tfirst_error" > $out
for v in c a; do for c in "aic_asg AIC_0 ASG_0" "y9 y9 y9"; do set -- $c
  for r in $(seq 1 20); do p=$R/asan.$v.$1; cp $IN/$1.paf $p.paf; rm -f $p.1aln; rc=0
    ASAN_OPTIONS=detect_leaks=0 $B/PAFtoALN.asan.$v -T8 $p $IN/$2.1gdb $IN/$3.1gdb 2> $p.err || rc=$?
    ne=$(awk '/ERROR: AddressSanitizer/ {n++} END {print n+0}' $p.err)
    fe=$(awk '/ERROR: AddressSanitizer/ {sub(/.*AddressSanitizer: /, ""); sub(/ on address.*/, ""); e=$0; f=1; next} f && /#0/ {sub(/.* in /, ""); print e " @ " $0; exit}' $p.err)
    [ "$ne" = 0 ] || cp $p.err $R/asan.$v.$1.r$r.err
    echo -e "PAFtoALN.asan.$v\t$1\t8\t$r\t$rc\t$ne\t$fe" >> $out
  done
  log "asan $v $1: $(awk -F'\t' -v b=PAFtoALN.asan.$v -v c=$1 '$1==b && $2==c {n++; if ($5!=0) f++; if ($6>0) e++} END {print n " runs, " f+0 " nonzero exits, " e+0 " runs with ASan errors"}' $out)"
done; done
for x in o1 o2 o3; do for r in $(seq 1 20); do p=$R/repro.asan.$x; rc=0
  ASAN_OPTIONS=detect_leaks=0 $B/repro.asan.$x $p.1tst 2> $p.err || rc=$?
  ne=$(awk '/ERROR: AddressSanitizer/ {n++} END {print n+0}' $p.err)
  fe=$(awk '/ERROR: AddressSanitizer/ {sub(/.*AddressSanitizer: /, ""); sub(/ on address.*/, ""); e=$0; f=1; next} f && /#0/ {sub(/.* in /, ""); print e " @ " $0; exit}' $p.err)
  [ "$ne" = 0 ] || cp $p.err $R/repro.asan.$x.r$r.err
  echo -e "repro.asan.$x\trepro\t8\t$r\t$rc\t$ne\t$fe" >> $out
done; log "asan repro $x: $(awk -F'\t' -v b=repro.asan.$x '$1==b {n++; if ($5!=0) f++; if ($6>0) e++} END {print n " runs, " f+0 " nonzero exits, " e+0 " runs with ASan errors"}' $out)"; done
log "end 03-asan"
