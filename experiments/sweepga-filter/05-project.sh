#!/usr/bin/env bash
# Project the 129 S288C#0 100 kb tiles (impg query -o bed -d 0, no -x) on one alignment set or on the syng index.
# Usage: 05-project.sh LABEL           (PAF of $W/align/LABEL)
#        05-project.sh syng.NAME ARGS  (syng index, extra impg query args)
# Output: $W/proj/LABEL/<i>.bed (i = 0-based line of windows.tsv), $W/proj/LABEL.done
set -euxo pipefail
W=/tmp/impg-paper/sweepga-filter
IMPG=$W/impg-2c123bf/target/release/impg
FA=$W/input/yeast11.fa
label=$1; shift
O=$W/proj/$label
log() { echo "[$(TZ=MST7 date '+%F %T MST')] $*"; }
rm -rf "$O" "$O.done"; mkdir -p "$O"
log "project $label impg=$($IMPG --version) extra=[$*] parallel=${PAR:-16}"
if [[ $label == syng.* ]]; then
  A=/tmp/impg-paper/seedfilter/data/yeast11.syng; IDX=()
else
  A=$W/align/$label/aln/alignments.paf
  $IMPG index -a "$A" -i "$O/aln.impg" -t 8 2> "$O/index.err"
  IDX=(-i "$O/aln.impg")
fi
awk -F'\t' '$5=="tile"{print NR-1"\t"$1}' "$W/input/windows.tsv" > "$O/tiles.tsv"
export IMPG A FA O; export IDX_S="${IDX[*]}" EXTRA="$*"
# shellcheck disable=SC2016
# A tile whose sequence has no alignment at all (e.g. chrMT with --min-map-length 20k) is not in the index: impg errors
# "Sequence ... not found in index"; that tile has 0 rows, recorded in $O/absent.txt. Any other error stops the script.
xargs -P "${PAR:-16}" -L 1 bash -c 'set -euo pipefail
  if ! $IMPG query -a "$A" $IDX_S -r "$1" -o bed -d 0 --sequence-files "$FA" -t 1 $EXTRA > "$O/$0.bed" 2> "$O/$0.err"; then
    grep -q "not found in index" "$O/$0.err" || { echo "query $0 $1 failed:"; tail -3 "$O/$0.err"; exit 1; } >&2
    : > "$O/$0.bed"; echo "$0 $1 not in index: 0 rows" >> "$O/absent.txt"
  fi' < "$O/tiles.tsv"
if [ -f "$O/absent.txt" ]; then log "tiles absent from the index: $(cat "$O/absent.txt")"; fi
log "end $label: $(ls "$O"/*.bed | wc -l) tiles, $(cat "$O"/*.bed | wc -l) rows"
rm -f "$O/aln.impg"
touch "$O.done"
