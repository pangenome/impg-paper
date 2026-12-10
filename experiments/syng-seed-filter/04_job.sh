#!/usr/bin/env bash
# One impg syng query: window index, region, drop fraction, mode (plain or x), repeat.
set -euxo pipefail
W=/tmp/impg-paper/seedfilter
IMPG=$W/impg-9f45c01/target/release/impg
GTIME=/gnu/store/310psr9h9kzzd4lbssxrzjg53zhqjxrq-time-1.9/bin/time
idx=$1 region=$2 frac=$3 mode=$4 rep=$5
out=$W/b/runs/$mode/$frac
mkdir -p $out
X=""
[ "$mode" = x ] && X="-x"
SYNG_EMIT_PROFILE=1 $GTIME -v $IMPG query -a $W/data/yeast11.syng -r "$region" -o bed -d 0 \
  --sequence-files $W/data/yeast11.fa -t 1 --syng-seed-drop-top-fraction $frac $X \
  > $out/$idx.rep$rep.bed 2> $out/$idx.rep$rep.err
echo "$(TZ=MST7 date '+%F %T MST') done $idx $region $frac $mode $rep"
