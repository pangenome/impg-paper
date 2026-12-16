#!/usr/bin/env bash
# Usage: W=... 12-onelib-md5.sh. git only (no build). md5 of ONElib.c/.h in ONEcode (2e0b35a, b06bbf5, ae38ddc), the FASTGA fork
# (bd3d794 racy, 55a1959 with ae38ddc) and onecode-rs (main e535096 lineage, PR branch onelib-ae38ddc). onecode-rs ONElib is newer
# ONEcode code (I64 list lengths) than FASTGA's copy, so their md5 cannot match. Instead we check that the ae38ddc change is the same
# in both: the changed lines of FASTGA bd3d794 -> ONEcode b06bbf5 equal those of FASTGA 55a1959 -> ONEcode ae38ddc.
set -euxo pipefail
W=${W:-/tmp/onelib-md5}; mkdir -p $W; cd $W
log() { echo "[$(date '+%F %T %Z')] $*"; }
for r in thegenemyers/ONEcode AndreaGuarracino/FASTGA pangenome/onecode-rs; do d=${r#*/}; [ -d $d ] || git clone -q https://github.com/$r.git $d; git -C $d fetch -q origin '+refs/heads/*:refs/remotes/origin/*'; done
show() { git -C $1 show $2:$3; }
for x in ONEcode:2e0b35a ONEcode:b06bbf5 ONEcode:ae38ddc FASTGA:bd3d794 FASTGA:55a1959; do d=${x%%:*}; c=${x#*:}
  echo -e "$d\t$c\tONElib.c\t$(show $d $c ONElib.c | md5sum | cut -d' ' -f1)\tONElib.h\t$(show $d $c ONElib.h | md5sum | cut -d' ' -f1)"; done
for c in origin/main origin/onelib-ae38ddc; do
  echo -e "onecode-rs\t$c $(git -C onecode-rs rev-parse --short $c)\tONElib.c\t$(show onecode-rs $c ONEcode/ONElib.c | md5sum | cut -d' ' -f1)\tONElib.h\t$(show onecode-rs $c ONEcode/ONElib.h | md5sum | cut -d' ' -f1)"; done
log "onecode-rs PR ONElib.h vs ONEcode ae38ddc ONElib.h"; cmp <(show onecode-rs origin/onelib-ae38ddc ONEcode/ONElib.h) <(show ONEcode ae38ddc ONElib.h)
log "onecode-rs PR ONElib.c vs ONEcode ae38ddc ONElib.c (expected: only the IMPG PATCH hunks, TMPDIR fallback and _Static_assert)"
rc=0; diff <(show ONEcode ae38ddc ONElib.c) <(show onecode-rs origin/onelib-ae38ddc ONEcode/ONElib.c) || rc=$?; test $rc = 1
log "FASTGA 55a1959 ONElib.h vs onecode-rs PR ONElib.h"
rc=0; diff <(show FASTGA 55a1959 ONElib.h) <(show onecode-rs origin/onelib-ae38ddc ONEcode/ONElib.h) || rc=$?; test $rc = 1
rc=0; diff <(show FASTGA bd3d794 ONElib.c) <(show ONEcode b06bbf5 ONElib.c) > d.before || rc=$?; test $rc = 1
rc=0; diff <(show FASTGA 55a1959 ONElib.c) <(show ONEcode ae38ddc ONElib.c) > d.after || rc=$?; test $rc = 1
grep '^[<>]' d.before > l.before; grep '^[<>]' d.after > l.after
log "changed lines FASTGA vs ONEcode, before ae38ddc $(wc -l < l.before), after $(wc -l < l.after); their difference:"
rc=0; diff l.before l.after || rc=$?; test $rc -le 1
log "end 12-onelib-md5"
