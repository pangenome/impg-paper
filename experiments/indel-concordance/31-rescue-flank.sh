#!/usr/bin/env bash
# (1) Keep the sweepga inversion-rescued FastGA records only if their centre is within D bp of the diagonal of either flanking chain
# piece (invlabel.py dev_flank), build the yeast12nd chrV graph (24-filter-paths.sh) and test the SyRI calls in it (invgraph.py).
# (2) The 5 kb local-distance graph has a 582,980-bp LV=0 site and the 2 kb one does not: add each record kept at 5 kb and not at
# 2 kb, one at a time, to the 2 kb PAF and build each graph.
# Usage: 31-rescue-flank.sh SCRIPTDIR THREADS   (on octopus01, after 30-rescue-grid.sh)
# Output: $W/invtruth/label.*.tsv (with dev_flank), graphs $W/ab_flank_d<D>/ and $W/ab_add5k_<i>/, $W/invtruth/add5k.tsv,
# $W/invtruth/invgraph.flank.tsv (also the fg_seqwish graph)
set -euxo pipefail
export TZ=CET-1
S=$(readlink -f "$1"); T=$2
W=/tmp/impg-paper/filter-paths; C=$W/classes/fg.records.tsv; PAF=$W/fg_default/debug/filtered.paf; A=$W/ablate; O=$W/invtruth
log() { echo "[$(date '+%F %T %Z')] $*" >&2; }
log "start 31-rescue-flank.sh: scripts $S ($(cat "$S/COMMIT")), classes $C, PAF $PAF ($(wc -l < "$PAF") records)"
python3 -I "$S/indel-concordance/invlabel.py" "$C" "$O/truth.tsv" "$O/label"
args=()
for D in 1000 2000 5000; do
  # label.records.tsv: $19 set, $23 dev_flank; keep plane-sweep records of the default PAF and rescued ones with dev_flank <= D
  awk -F'\t' -v OFS='\t' -v d=$D 'FILENAME ~ /label/ {if (FNR > 1 && $19 == "rescued" && $23 > d) x[$1 OFS $2 OFS $3 OFS $4 OFS $5 OFS $6 OFS $7]; next}
    FILENAME ~ /records/ {if (FNR > 1 && $18 == 1 && ($17 == 1 || !(($1 OFS $2 OFS $3 OFS $4 OFS $5 OFS $6 OFS $7) in x))) k[$1 OFS $2 OFS $3 OFS $4 OFS $5 OFS $6 OFS $7]; next}
    ($1 OFS $3 OFS $4 OFS $6 OFS $8 OFS $9 OFS $5) in k' "$O/label.records.tsv" "$C" "$PAF" > "$A/flank_d$D.paf"
  log "flank D $D: $(wc -l < "$A/flank_d$D.paf") records"
  args+=("ab_flank_d$D|--paf-file=$A/flank_d$D.paf --no-filter")
done
# records in the 5 kb PAF and not in the 2 kb PAF, one graph per record added to the 2 kb PAF
comm -13 <(sort "$A/grid_d2000_l0.paf") <(sort "$A/grid_d5000_l0.paf") > "$A/add5k.records.paf"
log "add5k: $(wc -l < "$A/add5k.records.paf") records in grid_d5000_l0 and not in grid_d2000_l0"
i=0
while IFS= read -r r; do
  i=$((i + 1)); { cat "$A/grid_d2000_l0.paf"; printf '%s\n' "$r"; } > "$A/add5k_$i.paf"
  args+=("ab_add5k_$i|--paf-file=$A/add5k_$i.paf --no-filter")
done < "$A/add5k.records.paf"
bash "$S/indel-concordance/24-filter-paths.sh" "$S" "$T" "${args[@]}"
{ printf 'i\tquery\tqs\tqe\tstrand\ttarget\tts\tte\tlv0_records\tlv0_max_ref\tlv0_max_pos\tbridges_chrV\tbridges_window\n'
  for ((j = 1; j <= i; j++)); do
    printf '%s\t%s\t' $j "$(sed -n ${j}p "$A/add5k.records.paf" | cut -f1,3-6,8,9)"
    awk -F'\t' '$1 ~ /impg.vcf$/ {printf "%s\t%s\t%s\t", $3, $4, $5}' "$W/ab_add5k_$j/sitewin.tsv"
    printf '%s\t%s\n' "$(awk '{print $1}' "$W/ab_add5k_$j/bridges.all.log")" "$(awk '{print $1}' "$W/ab_add5k_$j/bridges.win.log")"
  done; } > "$O/add5k.tsv"
cat "$O/add5k.tsv" >&2
# the unsmoothed seqwish-engine graph of the default PAF (no VCF: gfa2vcf rejects it) shows the orientation the alignments carry
for g in ab_flank_d1000 ab_flank_d2000 ab_flank_d5000 fg_seqwish; do
  v=$W/$g/impg.vcf; [ -s "$v" ] || { log "$g: no VCF (gfa2vcf rejected the GFA), empty lv0_s288c column"; v=/dev/null; }
  python3 -I "$S/indel-concordance/invgraph.py" "$W/$g/impg.gfa" $v "$O/truth.tsv" $g | if [ $g = ab_flank_d1000 ]; then cat; else tail -n +2; fi
done > "$O/invgraph.flank.tsv"
log "end 31-rescue-flank.sh"
