#!/usr/bin/env bash
# Candidate sites of povu b9ac5d6 (lv0probe) and the rebuilt LV=0 sites (analyze.py) for one impg graph and its gfa2vcf VCF.
# Usage: 01-probe.sh <graph dir with impg.gfa and impg.vcf> <out dir>   (on lambda01)
set -euxo pipefail
P=/scratch/guarracino/tmp/impg-paper/povu-lv0; D=$1; O=$2; REF='S288C#0#chrV'
log() { echo "[$(date '+%F %T %Z')] $*" >&2; }
mkdir -p "$O"; log "start 01-probe $D -> $O"
taskset -c 0-31 "$P/target-probe/release/lv0probe" "$D/impg.gfa" "$REF" > "$O/cands.tsv" 2> "$O/probe.log"
awk -F'\t' -v r="$REF" '$1 == "P" && $2 == r {gsub(",", "\n", $3); print $3; exit}' "$D/impg.gfa" > "$O/ref_steps.txt"
python3 "$P/src/analyze.py" "$O/cands.tsv" "$O/ref_steps.txt" "$D/impg.vcf" "$O/out" 2> "$O/analyze.log"
cat "$O/analyze.log" >&2; log "end 01-probe"
