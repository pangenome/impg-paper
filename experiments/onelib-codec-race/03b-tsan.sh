#!/usr/bin/env bash
# ThreadSanitizer on octopus01 (AMD EPYC 7402P, gcc 8.3): gcc 12 TSan on the tux hosts (EPYC 9274F, kernel 6.1) stops with
# "FATAL: ThreadSanitizer: unexpected memory mapping 0x8000...", also under setarch -R, so TSan runs here.
# Sources: $W/src/{a,b,c} (FastGA variants) and $W/src/{o1,o2,o3} (ONEcode b06bbf5, PR #7 head d4aa3e4, ae38ddc + repro.c),
# copied from the 00-build.sh host. Reproducer 3 runs each; PAFtoALN.tsan of a, b, c on aic_asg -T8 and y9 -T8, 3 runs each.
set -euxo pipefail
W=${W:-/tmp/impg-paper/onelib-race}; IN=$W/in; R=$W/res/tsan; mkdir -p $R $W/bin
export TMPDIR=$R/tmp; mkdir -p $TMPDIR
log() { echo "[$(date '+%F %T %Z')] $*"; }
log "start 03b-tsan on $(hostname), gcc $(gcc -dumpfullversion), kernel $(uname -r)"
tsw() { awk '/WARNING: ThreadSanitizer/ {n++} END {print n+0}' "$1"; }   # number of TSan warnings
# first frame of each access in each warning, "function file:line", counted
tsf() { awk '/WARNING: ThreadSanitizer/ {w=1; next} w && /^ +#0 / {f=$2 " " $3; sub(/ .*\//, " ", f); c[f]++} /^SUMMARY/ {w=0} END {for (k in c) printf "%dx %s; ", c[k], k}' "$1"; }
for n in o1 o2 o3; do (cd $W/src/$n && gcc -O1 -g -fsanitize=thread repro.c ONElib.c -lpthread -lz -lm -o $W/bin/repro.tsan.$n); done
for v in a b c; do (cd $W/src/$v && gcc -O1 -g -fsanitize=thread -fno-strict-aliasing -o $W/bin/PAFtoALN.tsan.$v PAFtoALN.c GDB.c alncode.c hash.c gene_core.c ONElib.c -lpthread -lm -lz); done
md5sum $W/src/*/ONElib.c $W/bin/*tsan*
out=$W/res/tsan.tsv; echo -e "binary\tcase\trun\trc\ttsan_warnings\tfirst_frames" > $out
for x in o1 o2 o3; do for r in 1 2 3; do rc=0; f=$R/repro.$x.r$r.err
  setarch $(uname -m) -R $W/bin/repro.tsan.$x $R/repro.$x.1tst 2> $f || rc=$?
  echo -e "repro.tsan.$x\trepro\t$r\t$rc\t$(tsw $f)\t$(tsf $f)" >> $out
done; done
for v in a b c; do for c in "aic_asg AIC_0 ASG_0" "y9 y9 y9"; do set -- $c; for r in 1 2 3; do p=$R/p2a.$v.$1; f=$p.r$r.err
  cp $IN/$1.paf $p.paf; rm -f $p.1aln; rc=0
  setarch $(uname -m) -R $W/bin/PAFtoALN.tsan.$v -T8 $p $IN/$2.1gdb $IN/$3.1gdb 2> $f || rc=$?
  echo -e "PAFtoALN.tsan.$v\t$1 -T8\t$r\t$rc\t$(tsw $f)\t$(tsf $f)" >> $out
done; done; done
cat $out
log "end 03b-tsan"
