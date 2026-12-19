#!/usr/bin/env bash
# Keep the sweepga inversion-rescued FastGA records only if at least MIN bp long (rescue distance unchanged), then build the
# yeast12nd chrV graph with impg graph --paf-file SUBSET --no-filter through 24-filter-paths.sh.
# Usage: 27-rescue-minlen.sh SCRIPTDIR THREADS   (on octopus01, after 26-paf-ablations.sh)
# Output: $W/ablate/rescue_min<MIN>.paf, graphs in $W/ab_rescue_min<MIN>/, rows in $W/filter-paths.tsv
set -euxo pipefail
export TZ=CET-1
S=$(readlink -f "$1"); T=$2
W=/tmp/impg-paper/filter-paths; C=$W/classes/fg.records.tsv; PAF=$W/fg_default/debug/filtered.paf; A=$W/ablate
log() { echo "[$(date '+%F %T %Z')] $*" >&2; }
log "start 27-rescue-minlen.sh: classes $C, PAF $PAF ($(wc -l < "$PAF") records)"
args=()
for m in 500 1000 2000 6000; do
  # $8 qlen, $17 plane sweep kept, $18 final: drop rescued (plane 0) records shorter than m
  awk -F'\t' -v OFS='\t' -v m=$m 'NR == FNR {if (FNR > 1 && $18 == 1 && ($17 == 1 || $8 >= m)) k[$1 OFS $2 OFS $3 OFS $4 OFS $5 OFS $6 OFS $7]; next}
    ($1 OFS $3 OFS $4 OFS $6 OFS $8 OFS $9 OFS $5) in k' "$C" "$PAF" > "$A/rescue_min$m.paf"
  log "rescue_min$m: $(wc -l < "$A/rescue_min$m.paf") of $(wc -l < "$PAF") records"
  args+=("ab_rescue_min$m|--paf-file=$A/rescue_min$m.paf --no-filter")
done
bash "$S/indel-concordance/24-filter-paths.sh" "$S" "$T" "${args[@]}"
log "end 27-rescue-minlen.sh"
