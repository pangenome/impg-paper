#!/usr/bin/env bash
# Graph wall time and smoothing time of each POA setting, one impg graph at a time with -t THREADS on an otherwise
# idle machine (run.sh runs settings in parallel, so its times include contention). D (env): root with bin/impg14 and poa-scores. Checks that each graph's md5 equals
# the run.sh graph of the same setting. Usage: timing.sh CHR THREADS SETTING...   (on octopus02, after run.sh)
set -euxo pipefail
export TZ=MST7
CHR=$1; T=$2; shift 2
D=${D:-/scratch/guarracino/tmp/impg-paper/indels}; R=$D/poa-scores; I=$R/$CHR/in; O=$R/$CHR/timing
export PATH=$D/bin/impg14:$PATH
log() { echo "[$(date '+%F %T %Z')] $*" >&2; }
mkdir -p "$O"; cd "$O"
log "start timing.sh: $CHR, threads $T, settings $*, load $(cut -d' ' -f1-3 /proc/loadavg)"
printf 'scores\tthreads\tgraph_wall_s\tsmoothing_s\tgfa_md5\tsame_as_run\n' > timing.tsv
for S in "$@"; do
  t0=$(date +%s.%N)
  impg graph --sequence-files "$I/$CHR.fa.gz" -a "$I/aln.paf" --gfa-engine pggb --poa-scoring "$S" -g g.gfa \
    --temp-dir "$O" --deterministic -t "$T" > "graph.${S//,/_}.log" 2>&1
  t1=$(date +%s.%N)
  sm=$(awk '/Seqwish done/ {for (i = 1; i <= NF; i++) if ($i ~ /^[0-9.]+s$/) a = substr($i, 1, length($i) - 1)} /Smoothing done/ {for (i = 1; i <= NF; i++) if ($i ~ /^[0-9.]+s$/) b = substr($i, 1, length($i) - 1)} END {if (a == "" || b == "") exit 1; printf "%.1f", b - a}' "graph.${S//,/_}.log")
  m=$(md5sum < g.gfa | cut -c1-8); r=$(tail -1 "$R/$CHR/${S//,/_}/graph.tsv" | cut -f8)
  printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$S" "$T" "$(awk -v a="$t0" -v b="$t1" 'BEGIN {printf "%.1f", b - a}')" "$sm" "$m" "$([ "$m" = "$r" ] && echo yes || echo no)" >> timing.tsv
  log "$(tail -1 timing.tsv), load $(cut -d' ' -f1-3 /proc/loadavg)"
  rm g.gfa
done
cat timing.tsv >&2
log "end timing.sh"
