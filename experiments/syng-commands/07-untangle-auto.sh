#!/usr/bin/env bash
# untangle -w auto -m 1k -n 5 of the 17 S288C#0 chromosomes against the other 6 S. cerevisiae haplotypes of yeast12, on the SYNG
# index of yeast12-cer and on the FastGA PAF of yeast12: time, memory, cut points and rows of each, back to back on the same cores.
# Usage: 07-untangle-auto.sh <build name> (binary copied to $W/bin/<name>.impg)
set -euxo pipefail
source "$(dirname "$0")/config.sh"
U=$W/bin/$1.impg; O=$W/untangle/auto-$1; mkdir -p $O
grep '^S288C#0#' $CER > $O/q.txt
grep -v '^S288C#' $CER > $O/r.txt
log "start: $U, $(wc -l < $O/q.txt) queries, $(wc -l < $O/r.txt) targets, $THREADS threads on cores $CORES"
run() { # name, then the input options
  local n=$1; shift
  taskset -c $CORES /usr/bin/time -v -o $O/$n.time $U untangle "$@" --sequence-files $SFA -Q $O/q.txt -R $O/r.txt -w auto -m 1k -n 5 \
    --cut-points-output $O/$n.cuts.tsv -t $THREADS -v 1 > $O/$n.bedpe 2> $O/$n.log
  log "$n: $(grep -vc '^#' $O/$n.bedpe) rows, $(wc -l < $O/$n.cuts.tsv) cut points, $(grep -E 'Elapsed|Maximum res' $O/$n.time | awk '{print $NF}' | tr '\n' ' ')"
}
run syng -a $SYNG --syng-max-chain-gap $GAP
run paf -a $PAF -i $PAF.impg
log end
