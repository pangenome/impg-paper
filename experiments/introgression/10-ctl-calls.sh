#!/bin/bash
# Introgression calls on the control untangle output (both target sets), margin 0.1, bridge 5 kb, minimum segment 2, 3, 5 and 10 kb,
# with experiments/yeast235/introgression_call.py unchanged; then recall of the Alpechin segments of D'Angiolo 2020 Supp. Table 3.
set -euxo pipefail
source "$(dirname "$0")/07-ctl-config.sh"
mkdir -p $W/calls
for L in 2000 3000 5000 10000; do
  python3 -I $S/introgression_call.py $W/untangle $W/calls/min$L 0.1 5000 $L $W/input/ctl.species.tsv $W/input/ctl.fa.fai all,noalp > $W/calls/min$L.log 2>&1 || { cat $W/calls/min$L.log >&2; exit 1; }
  grep -E 'kept' $W/calls/min$L.log >&2
done
python3 -I $S/11-ctl-recall.py $W $S/alpechin_dangiolo2020_table3.tsv "$ALPECHIN" 2000,3000,5000,10000 all,noalp > $W/recall.log 2>&1 || { cat $W/recall.log >&2; exit 1; }
cat $W/recall.log >&2
log "end"
