#!/usr/bin/env bash
# Part B: every window x drop fraction {0, 0.0005, 0.005, 0.05} x {plain, -x} x 3 repeats, 12 jobs at once, -t 1 each.
set -euxo pipefail
W=/tmp/impg-paper/seedfilter
log() { echo "[$(TZ=MST7 date '+%F %T MST')] $*"; }
mkdir -p $W/b
for rep in 1 2 3; do
  for mode in plain x; do
    for frac in 0 0.0005 0.005 0.05; do
      awk -v f=$frac -v m=$mode -v r=$rep '{print NR-1, $1, f, m, r}' $W/a/windows.tsv
    done
  done
done > $W/b/jobs.txt
log "jobs: $(wc -l < $W/b/jobs.txt), parallel 12, load before: $(cat /proc/loadavg)"
xargs -P 12 -L 1 bash $W/scripts/04_job.sh < $W/b/jobs.txt > $W/b/jobs.done.log
log "finished $(wc -l < $W/b/jobs.done.log) jobs, load after: $(cat /proc/loadavg)"
touch $W/b/runs.done
