#!/bin/bash
# Replaces the 44 chain (2026-12-11 21:40 MST): wait for 41-variant-runs.sh wfmash70 (PID $1) to exit, require its log to end with "end",
# write 41.wfmash70.done, and only then run 41-variant-runs.sh wfmash70_11.
set -euxo pipefail
cd /mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/introgression-ctl
while kill -0 $1 2>/dev/null; do sleep 60; done
if tail -1 logs/opt/41-variant-runs.wfmash70.log | grep -q "\] end$"; then echo 0 > logs/opt/41.wfmash70.done; else echo 1 > logs/opt/41.wfmash70.done; echo "wfmash70 failed, wfmash70_11 not started" >&2; exit 1; fi
rc=0; scripts/41-variant-runs.sh wfmash70_11 > logs/opt/41-variant-runs.wfmash70_11.log 2>&1 || rc=$?
echo $rc > logs/opt/41.wfmash70_11.done
exit $rc
