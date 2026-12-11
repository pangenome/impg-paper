#!/usr/bin/env bash
# Step 7, Fig. 5: conservation (impg depth), pseudo-homolog regions (impg untangle + phr_count.py, 2026 window rule)
# and introgressions (impg untangle per S. cerevisiae haplotype + introgression_call.py), on every alignment set.
# Usage: 07-fig5.sh SUB. SYNG is not an input here: impg d98a430 depth and untangle exit 1 on a .syng index.
# PHR: untangle all sequences against all, 5 kb windows from position 0, every target interval (-n 0 -j 0), identity
# >= 0.95, intervals >= 3 kb; phr_count.py scans each sequence from its start (map: every sequence parm) and from its end
# (qarm), at most 500 kb, a window passes with >= 5 intervals on each of >= 2 chromosomes (chromosome = contig name
# without the _N fragment suffix), the scan stops after 4 failing windows (experiments/phr-untangle).
# Introgression: each S. cerevisiae haplotype (SUB.species.tsv) against all other haplotypes, 1 kb windows, -n 0;
# margin 0.1, bridge 5 kb, segments >= 10 kb (experiments/introgression/README.md).
set -euxo pipefail
source "$(dirname "$0")/config.sh"
SUB=$1
A=$ROOT/analysis/$SUB
F5=$A/fig5
FA=$ROOT/input/$SUB.fa
SP=$ROOT/input/$SUB.species.tsv
T=$A/steps.tsv
mkdir -p "$F5"
log "start 07-fig5: subset $SUB, impg $IMPG, species $(cut -f2 "$SP" | sort | uniq -c | tr -s ' ' | paste -sd,)"
[ -s "$A/inputs.tsv" ] || { log "missing $A/inputs.tsv: run 03-index.sh first"; exit 1; }
echo "$FA.fai" > "$F5/fai.list"
cut -f1 "$FA.fai" | awk -F'#' '{c = $3; sub(/_[0-9]+$/, "", c); print $0 "\t" c "\tparm"}' > "$F5/chromosomes.parm.tsv"
sed 's/\tparm$/\tqarm/' "$F5/chromosomes.parm.tsv" > "$F5/chromosomes.qarm.tsv"
labels=()
while IFS=$'\t' read -r label file idx <&4; do
  O=$F5/$label; mkdir -p "$O/untangle"; labels+=("$label")
  src=(-a "$file" -i "$idx")
  # conservation
  timed "$T" "fig5.$label.depth" "$IMPG" depth "${src[@]}" --window-size 10000 --ref "${REF_HAP%%#*}" --fai-list "$F5/fai.list" --stats -O "$O/depth" -t "$THREADS" > "$O/depth.log" 2>&1
  log "$label depth: $(ls "$O"/depth* | wc -l) files; $(grep -v '^#' "$O/depth.summary.txt" | head -20 | paste -sd'|')"
  # PHR
  timed "$T" "fig5.$label.untangle.phr" "$IMPG" untangle "${src[@]}" --sequence-files "$FA" -w 5000 -n 0 -j 0 --min-result-identity 0.95 -l 3000 --cut-points-output "$O/phr.cuts.tsv" -t "$THREADS" > "$O/phr.bedpe" 2> "$O/phr.untangle.log"
  for arm in parm qarm; do
    python3 -I "$HERE/phr_count.py" --bedpe "$O/phr.bedpe" --cut-points "$O/phr.cuts.tsv" --window 5000 --max 500000 --min-count 5 --min-diff-chrs 2 \
      --min-consecutive-stop 4 --chromosome-map "$F5/chromosomes.$arm.tsv" --per-window-output "$O/phr.$arm.windows.tsv" > "$O/phr.$arm.tsv" 2> "$O/phr.$arm.log"
  done
  { head -1 "$O/phr.parm.tsv"; tail -q -n +2 "$O/phr.parm.tsv" "$O/phr.qarm.tsv"; } > "$O/phr.tsv"
  log "$label PHR: $(awk -F'\t' 'NR > 1 && $4 != "." {n++; bp += $5 - $4} END {print n + 0 " sequence ends with a PHR, " bp + 0 " bp"}' "$O/phr.tsv") of $(($(wc -l < "$O/phr.tsv") - 1)) ends"
  # introgression
  while IFS=$'\t' read -r h sp <&5; do
    [ "$sp" = "Saccharomyces cerevisiae" ] || continue
    n=${h/\#/-}
    grep "^$h#" "$FA.fai" | cut -f1 > "$O/untangle/$n.q.txt"
    grep -v "^$h#" "$FA.fai" | cut -f1 > "$O/untangle/$n.r.txt"
    timed "$T" "fig5.$label.untangle.$n" "$IMPG" untangle "${src[@]}" --sequence-files "$FA" -Q "$O/untangle/$n.q.txt" -R "$O/untangle/$n.r.txt" -w 1k -n 0 -t "$THREADS" > "$O/untangle/$n.bedpe" 2> "$O/untangle/$n.log"
    log "$label $h: $(grep -vc '^#' "$O/untangle/$n.bedpe") BEDPE rows"
  done 5< "$SP"
done 4< "$A/inputs.tsv"
log "introgression calls on ${labels[*]}"
python3 -I "$HERE/introgression_call.py" "$F5" "$F5/introgression" 0.1 5000 10000 "$SP" "$FA.fai" "$(IFS=,; echo "${labels[*]}")" > "$F5/introgression.log" 2>&1
grep -E 'positive control|outside the expected' "$F5/introgression.log" >&2
log "end 07-fig5"
