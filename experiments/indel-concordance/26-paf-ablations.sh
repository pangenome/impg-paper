#!/usr/bin/env bash
# Which FastGA records of the default sweepga filter make the 170 kb LV=0 site of the yeast12nd chrV graph? Write subsets of the
# default filtered PAF (fg_default/debug/filtered.paf) by pafclass.py class and filter step (classes/fg.records.tsv of
# 25-filter-classes.sh), then build each with impg graph --paf-file SUBSET --no-filter through 24-filter-paths.sh.
# Usage: 26-paf-ablations.sh SCRIPTDIR THREADS   (on octopus01, after 24-filter-paths.sh fg_default fg_sj0 and 25-filter-classes.sh)
# Output: $W/ablate/<subset>.paf, graphs in $W/ab_<subset>/, rows in $W/filter-paths.tsv
set -euxo pipefail
export TZ=CET-1
S=$(readlink -f "$1"); T=$2
W=/tmp/impg-paper/filter-paths; C=$W/classes/fg.records.tsv; PAF=$W/fg_default/debug/filtered.paf; A=$W/ablate
log() { echo "[$(date '+%F %T %Z')] $*" >&2; }
mkdir -p "$A"
log "start 26-paf-ablations.sh: scripts $S ($(cat "$S/COMMIT")), classes $C, PAF $PAF ($(wc -l < "$PAF") records)"
# subset name and awk condition on the class table ($10 class, $17 plane, $18 final)
SUBSETS=(
  'norescue|$17 == 1'                              # drop the records only the inversion rescue keeps (plane sweep dropped them)
  'noinvoff|$10 != "inv_off"'                      # drop every inverted record far from the pair chain
  'chain_invnear|$10 == "chain" || $10 == "inv_near"'  # keep the pair chains and the inversions on them
  'chain|$10 == "chain"'                           # keep the pair chains only
)
args=()
for s in "${SUBSETS[@]}"; do
  n=${s%%|*}; cond=${s#*|}
  awk -F'\t' -v OFS='\t' 'NR == FNR {if (FNR > 1 && $18 == 1 && ('"$cond"')) k[$1 OFS $2 OFS $3 OFS $4 OFS $5 OFS $6 OFS $7]; next}
    ($1 OFS $3 OFS $4 OFS $6 OFS $8 OFS $9 OFS $5) in k' "$C" "$PAF" > "$A/$n.paf"
  log "$n ($cond): $(wc -l < "$A/$n.paf") of $(wc -l < "$PAF") records"
  args+=("ab_$n|--paf-file=$A/$n.paf --no-filter")
done
# the longest kept record of each sequence pair (query, target), ties to the first in the PAF
awk -F'\t' -v OFS='\t' '{k = $1 OFS $6; l = $4 - $3; if (!(k in b) || l > b[k]) {b[k] = l; r[k] = $0}} END {for (k in r) print r[k]}' "$PAF" | sort -k1,1 -k6,6 > "$A/longest.paf"
log "longest: $(wc -l < "$A/longest.paf") of $(wc -l < "$PAF") records, one per pair"
args+=("ab_longest|--paf-file=$A/longest.paf --no-filter")
bash "$S/indel-concordance/24-filter-paths.sh" "$S" "$T" "${args[@]}"
log "end 26-paf-ablations.sh"
