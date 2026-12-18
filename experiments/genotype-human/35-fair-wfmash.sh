#!/usr/bin/env bash
# impg graph path with wfmash (32-fair.sh impgw, user 2026-12-18), after the SYNG run of each impg runner, on the same cores:
# 96-111,224-239 after logs/syng.done, and 64-79,192-207 after logs/syng.extra.done if 34-fair-extra.sh started that runner.
set -euxo pipefail
S0=$(cd "$(dirname "$0")" && pwd); source "$S0/config.sh"
L=$W/fair/logs
second() { until [ -s "$L/syng.extra.done" ] || [ -s "$L/impgw.done" ]; do sleep 60; done
  [ -s "$L/syng.extra.done" ] || exit 0; rc=0; bash "$S0/32-fair.sh" run impgw 64-79,192-207 > "$L/impgw.extra.log" 2>&1 || rc=$?; echo $rc > "$L/impgw.extra.done"; }
second & p=$!
until [ -s "$L/syng.done" ]; do sleep 60; done
rc=0; bash "$S0/32-fair.sh" run impgw 96-111,224-239 > "$L/impgw.log" 2>&1 || rc=$?; echo $rc > "$L/impgw.done"
wait $p
