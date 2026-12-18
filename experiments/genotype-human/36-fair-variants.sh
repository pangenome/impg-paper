#!/usr/bin/env bash
# impg wfmash variants (32-fair.sh impgwk, impgwp, impgwb; user 2026-12-18), one after the other on each impg core set,
# after that core set's impgw run (logs/impgw.done, logs/impgw.extra.done).
set -euxo pipefail
S0=$(cd "$(dirname "$0")" && pwd); source "$S0/config.sh"
L=$W/fair/logs
chain() { local after=$1 cores=$2 sfx=$3 v rc; until [ -s "$L/$after" ]; do sleep 60; done
  for v in impgwk impgwp impgwb; do rc=0; bash "$S0/32-fair.sh" run $v "$cores" > "$L/$v$sfx.log" 2>&1 || rc=$?; echo $rc > "$L/$v$sfx.done"; done; }
chain impgw.extra.done 64-79,192-207 .extra & p=$!
chain impgw.done 96-111,224-239 ""
wait $p
