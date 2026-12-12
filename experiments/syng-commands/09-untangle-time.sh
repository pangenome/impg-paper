#!/usr/bin/env bash
# Back to back on the same cores and threads: untangle -w 100 -n 0 of each Alpechin query on the hs11 PAF of the ctl panel (index
# ctl.impg) and on its SYNG index, with the query and target lists of the hs11 run. The hs11 BEDPE must equal the committed one.
# Usage: 09-untangle-time.sh <build name> (binary copied to $W/bin/<name>.impg)
set -euxo pipefail
source "$(dirname "$0")/config.sh"
U=$W/bin/$1.impg; P=$CTL/opt/panels/ctl; D=$CTL/opt/detect/hs11; H=$D/untangle/ctl/w100/untangle
O=$W/untangle/time-$1; mkdir -p $O
log "start: $U, $THREADS threads on cores $CORES, load $(cut -d' ' -f1-3 /proc/loadavg)"
for n in AHL-0 AIE-0 AVB-0 CPG_1a-0; do
  for x in "hs11 -a $D/aln/alignments.paf -i $D/ctl.impg" "syng -a $W/syng/ctl/ctl.syng --syng-max-chain-gap $GAP"; do
    set -- $x; m=$1; shift
    taskset -c $CORES /usr/bin/time -v -o $O/$m.$n.time $U untangle "$@" --sequence-files $P/ctl.fa -Q $H/$n.q.txt -R $H/$n.r.txt \
      -w 100 -n 0 -t $THREADS > $O/$m.$n.bedpe 2> $O/$m.$n.log
    log "$m $n: $(grep -vc '^#' $O/$m.$n.bedpe) rows, $(grep -E 'Elapsed|Maximum res' $O/$m.$n.time | awk '{print $NF}' | tr '\n' ' ')load $(cut -d' ' -f1 /proc/loadavg)"
  done
  cmp $O/hs11.$n.bedpe $H/$n.bedpe
  cmp $O/syng.$n.bedpe $W/untangle/ctl-w100/$n.bedpe
done
log end
