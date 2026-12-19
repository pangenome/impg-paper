#!/usr/bin/env bash
# Classify the raw FastGA and wfmash records of the yeast12nd chrV graphs of 24-filter-paths.sh (pafclass.py: chain piece, near,
# off-diagonal, inverted, no chain) with the sweepga step that keeps each (plane sweep = the --scaffold-jump 0 PAF, final = the
# default PAF), and find the records that make bridge nodes (bridgerec.py) in each graph built from those records.
# Usage: 25-filter-classes.sh SCRIPTDIR 'aligner|raw+plane+final settings|graph settings' ...   (on octopus01, after 24-filter-paths.sh)
# Output: $W/classes/<aligner>.records.tsv, $W/classes/<graph>.bridges.{nodes,records}.tsv, $W/classes/summary.tsv
set -euxo pipefail
export TZ=CET-1
S=$(readlink -f "$1"); shift
W=/tmp/impg-paper/filter-paths; O=$W/classes; REFP=S288C#0#chrV
log() { echo "[$(date '+%F %T %Z')] $*" >&2; }
mkdir -p "$O"
log "start 25-filter-classes.sh: scripts $S ($(cat "$S/COMMIT")), sets $*"
for st in "$@"; do
  IFS='|' read -r al runs graphs <<< "$st"; IFS=+ read -r raw plane final <<< "$runs"
  python3 -I "$S/indel-concordance/pafclass.py" "$W/$raw/debug/raw.paf" "$W/$plane/debug/filtered.paf" "$W/$final/debug/filtered.paf" 5000 10000 > "$O/$al.records.tsv" 2> "$O/$al.records.log"
  log "$al: raw $raw, plane $plane, final $final"; cat "$O/$al.records.log" >&2
  for g in ${graphs//+/ }; do
    python3 -I "$S/indel-concordance/bridgerec.py" "$W/$g/impg.gfa" $REFP 5000 "$W/$g/debug/filtered.paf" "$O/$al.records.tsv" 80768 251170 23 "$O/$g.bridges" 2> "$O/$g.bridges.log"
    log "$g bridges:"; cat "$O/$g.bridges.log" >&2
  done
done
# class x step counts with query-length quartiles, one row per aligner, class, plane, final
{ printf 'aligner\tclass\tplane\tfinal\trecords\tqlen_median\tqlen_p90\tqlen_max\n'
  for st in "$@"; do
    al=${st%%|*}; f=$O/$al.records.tsv
    awk -F'\t' 'NR > 1 {print $10 "\t" $17 "\t" $18 "\t" $8}' "$f" | sort -k1,1 -k2,2n -k3,3n -k4,4n \
      | awk -F'\t' -v al="$al" 'function out() {if (n) {p = int(n * 0.9); if (p < 1) p = 1; printf "%s\t%s\t%d\t%d\t%d\t%d\n", al, k, n, l[int((n + 1) / 2)], l[p], l[n]}}
          {kk = $1 "\t" $2 "\t" $3; if (kk != k) {out(); k = kk; n = 0} l[++n] = $4} END {out()}'
  done; } > "$O/summary.tsv"
cat "$O/summary.tsv" >&2
log "end 25-filter-classes.sh"
