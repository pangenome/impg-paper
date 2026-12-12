#!/usr/bin/env bash
# Defect (c): impg genotype cos --graph on the chrIV:647145-662145 region graph (impg query -o gfa, P-lines named
# PATH:start-end) and the pos.S288C.30 projection of genotype-genes (read only). Runs --target-path as the full P-line name,
# as name:0-15000, and without --target-path. Keeps the top 5 calls of each run and the candidate rows.
# Usage: 04-cos-target-path.sh IMPG OUTDIR   (lambda01)
set -euxo pipefail
source "$(dirname "$0")/config.sh"
BIN=$1; O=$2; mkdir -p "$O"; D=$GG/graph/complex/chrIV_647145_662145; T='S288C#0#chrIV:647145-662145'
log "start defect (c) with $("$BIN" --version); P-lines: $(grep '^P' "$D/g.gfa" | cut -f2 | tr '\n' ' ')"
printf 'run\texit\tlast_stderr_line\n' > "$O/c.tsv"
for v in "name|--target-path|$T" "name_interval|--target-path|$T:0-15000" "none||"; do
  IFS='|' read -r n opt val <<< "$v"; rc=0
  "$BIN" genotype cos --graph "$D/g.gfa" --proj "$D/pos.S288C.30.proj" ${opt:+$opt "$val"} --ploidy 2 --top-n 5 -t 1 > "$O/c.$n.tsv" 2> "$O/c.$n.log" || rc=$?
  printf '%s\t%s\t%s\n' "$n" "$rc" "$(grep -v '^\s*$' "$O/c.$n.log" | tail -1)" >> "$O/c.tsv"
done
column -t -s $'\t' "$O/c.tsv" >&2
for n in name name_interval none; do [ -s "$O/c.$n.tsv" ] && { echo "== $n"; grep -v '^##' "$O/c.$n.tsv" | head -8 | cut -f1-8; } >&2 || true; done
log "end defect (c)"
