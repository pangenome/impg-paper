#!/usr/bin/env bash
# Human steps and gapped ceiling as soon as the syncmer dump exists (they need only h_diag and the dump), in parallel with the concurrent N runs.
# h03-runs.sh skips both when their tables exist. -> $W/h05-steps-gapped.done
set -euxo pipefail
export WIN=/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/syng-offset-slack/data/human-windows.tsv
source "$(dirname "$0")/config.sh"
H=$D/human; FA=$D/human5.fa; DRV=$1
log "start h05-steps-gapped: waiting for $W/dump/human5.tsv (h04 driver pid $DRV)"
while [ ! -s $W/dump/human5.tsv ]; do kill -0 $DRV 2>/dev/null || { log "ERROR: h04 driver exited before the dump"; exit 1; }; sleep 30; done
log "dump ready: $(wc -l < $W/dump/human5.tsv) syncmers"
awk -F'\t' -v OFS='\t' '{n=$4; sub(/_.*/, "", n); print "CHM13#0#"$1, $2, $3, n}' $H/chm13v2.0_censat_v2.1.bed > $W/tmp/chm13.censat.bed
awk -F'\t' -v OFS='\t' '{print "CHM13#0#"$1, $2, $3, "SD"}' $H/chm13v2.0_SD.bed > $W/tmp/chm13.SD.bed
awk -F'\t' -v OFS='\t' '$7=="Simple_repeat"||$7=="Low_complexity"||$7=="Satellite" {print "CHM13#0#"$1, $2, $3, $7}' $H/chm13v2.0_RepeatMasker_4.1.2p1.2022Apr14.bed > $W/tmp/chm13.RMtandem.bed
taskset -c 225 python3 $S/steps.py $FA $W/dump/human5.tsv $W/tables/human5.steps $W/tmp/chm13.censat.bed:censat $W/tmp/chm13.SD.bed:SD $W/tmp/chm13.RMtandem.bed:RM_tandem > $W/logs/h05-steps.log 2>&1 & SP=$!
taskset -c 226 python3 $S/gapped.py $WIN $W/out/h_diag $S/human5-diag.groups $W/dump/human5.tsv $W/tables/human5.gapped > $W/logs/h05-gapped.log 2>&1 & GP=$!
wait $SP || { log "ERROR steps.py failed, see $W/logs/h05-steps.log"; exit 1; }; log "end steps.py"
wait $GP || { log "ERROR gapped.py failed, see $W/logs/h05-gapped.log"; exit 1; }; log "end gapped.py"
touch $W/h05-steps-gapped.done; log "end h05-steps-gapped"
