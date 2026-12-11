#!/bin/bash
# Iterative exclusion of S. cerevisiae targets that carry the same introgression (26-twopass.py) on panel ctl, untangle configuration U:
# pass 1 = introgression_call.py with SEED options on the all-pairs untangle; pass k+1 = the same call on the BEDPE filtered with the
# calls of pass k (always filtering the all-pairs BEDPE); 3 passes; then 19-opt-grid-run.sh (every caller configuration) on the BEDPE of the last pass.
# Usage: 27-twopass.sh NAME UNTANGLE_CONFIG "SEED: margin bridge minlen [options]"
set -euxo pipefail
source "$(dirname "$0")/07-ctl-config.sh"
name=$1; u=$2; seed=$3
D=$W/opt/twopass/$name
P=$W/opt/panels/ctl
mkdir -p $D
log "start: two-pass $name, untangle $u, seed call: $seed"
prev=$W/opt/untangle
for k in 1 2 3; do
  mkdir -p $D/pass$k
  python3 -I $S/introgression_call.py $prev/ctl $D/pass$k/calls $seed $P/ctl.species.tsv $P/ctl.fa.fai $u > $D/pass$k/calls.log 2>&1
  log "pass $k: $(grep -hc 'yes$' $D/pass$k/calls/segments.$u.*.tsv | paste -sd+ | bc) kept segments over the S. cerevisiae haplotypes"
  nxt=$D/pass$((k+1))/untangle
  python3 -I $S/26-twopass.py $W/opt/untangle/ctl/$u/untangle $D/pass$k/calls $u $P/ctl.species.tsv $nxt/ctl/$u/untangle 2> $D/pass$k/filter.log
  cat $D/pass$k/filter.log >&2
  prev=$nxt
done
$S/19-opt-grid-run.sh $prev $D/grid ctl
log "end"
