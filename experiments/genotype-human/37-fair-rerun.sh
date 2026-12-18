#!/usr/bin/env bash
# Clean reruns of fair-run jobs that shared their cores with another agent's build (lambda01 cores 32-95, 2026-12-18 11:06-11:56
# CET = 03:06-03:56 -07:00, the log time zone).
#   list            writes FA/contended.tsv: tool, key, cores, start, end of every job of a runner on 64-79 or 80-95 that overlapped
#   rerun TOOL CORES moves the listed jobs of TOOL to FA/contended/ (outputs and steps table), reruns them with 32-fair.sh on CORES
#                   (same 4 jobs x 8 threads), then compares the calls (non-# lines) old against new into FA/contended/TOOL.calls_check.tsv
#   auto            both, in order, once the runs end (writes FA/logs/rerun.done)
set -euxo pipefail
S0=$(cd "$(dirname "$0")" && pwd); source "$S0/config.sh"
FA=$W/fair; A='2026-12-18T03:06:00'; Z='2026-12-18T03:56:00'
case $1 in
list)
  for f in "$FA"/logs/*/*.64-79_192-207.log "$FA"/logs/*/*.80-95_208-223.log; do
    s=$(grep -m1 -oE '^\[[^]]+\] start [a-z]+ [a-z]+ ' "$f" | cut -c2-20) || continue   # skipped jobs have no start line
    e=$(grep -m1 -oE '^\[[^]]+\] end [a-z]+ [a-z]+ ' "$f" | cut -c2-20 || true); [ -n "$e" ] || e=9999
    t=$(basename "$(dirname "$f")"); k=$(basename "$f"); c=${k#*.}; k=${k%%.*}
    [[ "$s" < "$Z" && "$e" > "$A" ]] && printf '%s\t%s\t%s\t%s\t%s\n' "$t" "$k" "${c%.log}" "$s" "$e"
  done > "$FA/contended.tsv"
  log "contended jobs: $(wc -l < "$FA/contended.tsv"): $(cut -f1 "$FA/contended.tsv" | sort | uniq -c | tr '\n' ' ')";;
rerun)
  TOOL=$2; CPUS=$3; C=$FA/contended/$TOOL; mkdir -p "$C"
  awk -v t="$TOOL" '$1 == t' "$FA/contended.tsv" | while IFS=$'\t' read -r t k c s e; do
    [ -d "$C/$k" ] || { mv "$FA/$TOOL/$k" "$C/$k"; mv "$FA/steps/$TOOL.$k.tsv" "$C/$k.steps.tsv"; }
  done
  log "rerun $TOOL: $(ls "$C" | grep -vc '\.') jobs on $CPUS"
  bash "$S0/32-fair.sh" run "$TOOL" "$CPUS"
  for d in "$C"/*/; do k=$(basename "$d")
    for f in $(cd "$d" && ls *.cos.tsv */*/*.cosigt_genotype.tsv *.default.calls.tsv 2>/dev/null); do
      rc=0; cmp -s <(grep -v '^#' "$d/$f") <(grep -v '^#' "$FA/$TOOL/$k/$f") || rc=$?; printf '%s\t%s\t%s\n' "$k" "$f" "$rc"
    done
  done > "$C.calls_check.tsv"
  log "rerun $TOOL: $(awk '$3 != 0' "$C.calls_check.tsv" | wc -l) of $(wc -l < "$C.calls_check.tsv") call files differ";;
auto)   # after both COSIGT runners: list, COSIGT on 80-95; after impgw on 64-79: impg, syng on 64-79
  L=$FA/logs; until [ -s "$L/cosigt.done" ] && [ -s "$L/cosigt.extra.done" ]; do sleep 60; done
  bash "$0" list
  bash "$0" rerun cosigt 80-95,208-223 > "$L/rerun.cosigt.log" 2>&1 & p=$!
  until [ -s "$L/impgw.extra.done" ]; do sleep 60; done
  for t in $(cut -f1 "$FA/contended.tsv" | grep -v cosigt | sort -u); do bash "$0" rerun "$t" 64-79,192-207 > "$L/rerun.$t.log" 2>&1; done
  wait $p;;
*) log "unknown mode $1"; exit 1;;
esac
