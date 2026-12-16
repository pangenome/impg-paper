#!/usr/bin/env bash
# Chained end of the pilot rerun: waits for logs/cosigt.done, then scoring (17-rerun.sh score) and the time tables (19-time.py).
# Writes logs/score.done and logs/time.done with the exit codes.
set -euxo pipefail
F=/moosefs/guarracino/impg-paper/genotype-human-full; cd "$F"
export FULL=1 FULL_SAMPLES="HG00438 HG00621 HG00673 HG00733 HG00735"
while [ ! -s logs/cosigt.done ]; do sleep 120; done
echo "[$(date -Is)] cosigt.done $(cat logs/cosigt.done)"
rc=0; bash scripts/17-rerun.sh score 0-63 > logs/score.log 2>&1 || rc=$?; echo $rc > logs/score.done
rc=0; python3 -I scripts/19-time.py score/rerun.time > logs/time.log 2>&1 || rc=$?; echo $rc > logs/time.done
echo "[$(date -Is)] end"
