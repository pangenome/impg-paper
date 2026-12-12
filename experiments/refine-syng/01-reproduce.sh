#!/usr/bin/env bash
# Run refine, similarity, depth and untangle of one impg build on the yeast12-cer SYNG index, on the CUP1 region of
# 05-region.sh (S288C#0#chrVIII:208042-238213), and record exit code, wall time and the last stderr lines.
# Usage: 01-reproduce.sh <base|fix>
set -euxo pipefail
source "$(dirname "$0")/config.sh"
v=$1; BIN=$W/$v/target/release/impg; O=$W/out/reproduce-$v; mkdir -p $O
R='S288C#0#chrVIII:208042-238213'
TSV=$O/exit.tsv; printf "command\texit\twall_s\tstdout_lines\n" > $TSV
log "start reproduce $v: $($BIN --version), SYNG $SYNG, region $R"
run() { # run <name> <impg args...>
  local name=$1; shift
  log "run $v $name: $BIN $*"
  local t0 rc=0; t0=$(date +%s.%N)
  taskset -c $CORES $BIN "$@" > $O/$name.out 2> $O/$name.err || rc=$?
  printf "%s\t%s\t%.2f\t%s\n" $name $rc "$(echo "$(date +%s.%N) - $t0" | bc)" "$(wc -l < $O/$name.out)" >> $TSV
  log "end $v $name: exit $rc, stderr tail: $(tail -2 $O/$name.err | tr '\n' ' ')"
}
run refine refine -a $SYNG --sequence-files $SFA -r "$R" -d $D --pansn-mode haplotype --syng-max-chain-gap $GAP -t $THREADS
run refine-nosyngopt refine -a $SYNG --sequence-files $SFA -r "$R" -d $D --pansn-mode haplotype -t $THREADS
run similarity similarity -a $SYNG --sequence-files $SFA -r "$R" -d $D --gfa-engine poa --delim '#' --delim-pos 2 -t $THREADS
run depth depth -a $SYNG -r "$R" -t $THREADS
run untangle untangle -a $SYNG --sequence-files $SFA -q 'ABA#0#chrVIII' -r 'S288C#0#chrVIII' -w 10000 -t $THREADS
column -t $TSV
log "end reproduce $v"
