#!/usr/bin/env bash
# Adds a second runner per tool to the fair run (32-fair.sh) once the graph-cost experiment has left cores 64-95 and 192-223
# (user 2026-12-18): impg (then SYNG) on 64-79,192-207, COSIGT on 80-95,208-223, the same 4 jobs x 8 threads as the first runners.
# Waits until no process of graph-cost has been seen for 10 checks 60 s apart.
set -euxo pipefail
S0=$(cd "$(dirname "$0")" && pwd); source "$S0/config.sh"
FA=$W/fair; L=$FA/logs; P=graph-; P=${P}cost/   # pattern split so that this script's command line does not match it
n=0; while [ $n -lt 10 ]; do if ps -eo args | grep -F "$P" | grep -vq grep; then n=0; else n=$((n + 1)); fi; sleep 60; done
log "graph-cost gone for 10 min: starting the second runners, impg $(ls "$FA"/impg/*_*/done 2>/dev/null | wc -l) and COSIGT $(ls "$FA"/cosigt/*_*/done 2>/dev/null | wc -l) regions done"
bash "$S0/32-fair.sh" run cosigt 80-95,208-223 > "$L/cosigt.extra.log" 2>&1 & c=$!
rc=0; bash "$S0/32-fair.sh" run impg 64-79,192-207 > "$L/impg.extra.log" 2>&1 || rc=$?; echo $rc > "$L/impg.extra.done"
[ $rc != 0 ] || { rc=0; bash "$S0/32-fair.sh" run syng 64-79,192-207 > "$L/syng.extra.log" 2>&1 || rc=$?; echo $rc > "$L/syng.extra.done"; }
rc=0; wait $c || rc=$?; echo $rc > "$L/cosigt.extra.done"
