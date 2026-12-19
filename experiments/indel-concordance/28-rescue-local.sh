#!/usr/bin/env bash
# Keep the sweepga inversion-rescued FastGA records only if their centre is within D bp of the local pair diagonal (pafclass.py dev, nearest chain piece), then build the
# yeast12nd chrV graph with impg graph --paf-file SUBSET --no-filter through 24-filter-paths.sh.
# Usage: 28-rescue-local.sh SCRIPTDIR THREADS   (on octopus01, after 26-paf-ablations.sh)
# Output: $W/ablate/rescue_dev<D>.paf, graphs in $W/ab_rescue_dev<D>/, rows in $W/filter-paths.tsv
set -euxo pipefail
export TZ=CET-1
S=$(readlink -f "$1"); T=$2
W=/tmp/impg-paper/filter-paths; C=$W/classes/fg.records.tsv; PAF=$W/fg_default/debug/filtered.paf; A=$W/ablate
log() { echo "[$(date '+%F %T %Z')] $*" >&2; }
log "start 28-rescue-local.sh: classes $C, PAF $PAF ($(wc -l < "$PAF") records)"
args=()
for m in 1000 2000 5000 10000 20000; do
  # $13 dev, $17 plane sweep kept, $18 final: drop rescued (plane 0) records farther than m from the local diagonal
  awk -F'\t' -v OFS='\t' -v m=$m 'NR == FNR {if (FNR > 1 && $18 == 1 && ($17 == 1 || $13 <= m)) k[$1 OFS $2 OFS $3 OFS $4 OFS $5 OFS $6 OFS $7]; next}
    ($1 OFS $3 OFS $4 OFS $6 OFS $8 OFS $9 OFS $5) in k' "$C" "$PAF" > "$A/rescue_dev$m.paf"
  log "rescue_dev$m: $(wc -l < "$A/rescue_dev$m.paf") of $(wc -l < "$PAF") records"
  args+=("ab_rescue_dev$m|--paf-file=$A/rescue_dev$m.paf --no-filter")
done
bash "$S/indel-concordance/24-filter-paths.sh" "$S" "$T" "${args[@]}"
log "end 28-rescue-local.sh"
