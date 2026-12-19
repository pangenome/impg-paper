#!/usr/bin/env bash
# The 582,980-bp LV=0 site of the 5 kb local-distance graph (grid_d5000_l0) comes back from no single record of the 14 that 5 kb adds
# to 2 kb (31-rescue-flank.sh, add5k.tsv). Leave each of the 14 out of the 5 kb PAF, build each graph (24-filter-paths.sh): the
# records whose removal removes the site are the ones it needs.
# Usage: 32-add5k-loo.sh SCRIPTDIR THREADS   (on octopus01, after 31-rescue-flank.sh)
# Output: graphs $W/ab_loo5k_<i>/, $W/invtruth/loo5k.tsv
set -euxo pipefail
export TZ=CET-1
S=$(readlink -f "$1"); T=$2
W=/tmp/impg-paper/filter-paths; A=$W/ablate; O=$W/invtruth
log() { echo "[$(date '+%F %T %Z')] $*" >&2; }
log "start 32-add5k-loo.sh: scripts $S ($(cat "$S/COMMIT")), $(wc -l < "$A/add5k.records.paf") records in $A/add5k.records.paf"
args=(); i=0
while IFS= read -r r; do
  i=$((i + 1)); grep -vxF "$r" "$A/grid_d5000_l0.paf" > "$A/loo5k_$i.paf"
  [ $(($(wc -l < "$A/grid_d5000_l0.paf") - $(wc -l < "$A/loo5k_$i.paf"))) = 1 ] || { log "loo5k_$i: not exactly one record removed"; exit 1; }
  args+=("ab_loo5k_$i|--paf-file=$A/loo5k_$i.paf --no-filter")
done < "$A/add5k.records.paf"
bash "$S/indel-concordance/24-filter-paths.sh" "$S" "$T" "${args[@]}"
{ printf 'i\tquery\tqs\tqe\tstrand\ttarget\tts\tte\tlv0_records\tlv0_max_ref\tlv0_max_pos\tbridges_chrV\tbridges_window\n'
  for ((j = 1; j <= i; j++)); do
    printf '%s\t%s\t' $j "$(sed -n ${j}p "$A/add5k.records.paf" | cut -f1,3-6,8,9)"
    awk -F'\t' '$1 ~ /impg.vcf$/ {printf "%s\t%s\t%s\t", $3, $4, $5}' "$W/ab_loo5k_$j/sitewin.tsv"
    printf '%s\t%s\n' "$(awk '{print $1}' "$W/ab_loo5k_$j/bridges.all.log")" "$(awk '{print $1}' "$W/ab_loo5k_$j/bridges.win.log")"
  done; } > "$O/loo5k.tsv"
cat "$O/loo5k.tsv" >&2
log "end 32-add5k-loo.sh"
