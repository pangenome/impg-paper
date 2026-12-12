#!/usr/bin/env bash
# CPU seconds and average busy cores of the partition phase of a running benchc.sh run: waits for "Lacing" in its log,
# then reads utime+stime of the impg process. Usage: phasecpu.sh RUNDIR (e.g. W/run/34be92a.t8.r1)
set -euxo pipefail
O=$1
until p=$(ps --ppid "$(ps -eo pid,args | awk -v o="$O/time" '$0 ~ "time -f" && index($0, o) {print $1; exit}')" -o pid= | head -1) && [ -n "$p" ]; do sleep 2; done
p=${p// /}; until grep -aq 'Lacing [0-9]* partition GFAs' $O/partition.log; do sleep 1; done
tck=$(getconf CLK_TCK); read -r u s st < <(awk '{print $14, $15, $22}' /proc/$p/stat); up=$(cut -d' ' -f1 /proc/uptime)
cpu=$(echo "($u + $s) / $tck" | bc -l); el=$(echo "$up - $st / $tck" | bc -l)
printf 'PHASECPU %s partition_phase_elapsed_s %.0f cpu_s %.0f avg_cores %.2f\n' "$O" "$el" "$cpu" "$(echo "$cpu / $el" | bc -l)"
