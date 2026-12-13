#!/usr/bin/env bash
# Follow-up of 15-y176-site.sh part b: gfa2vcf LV=0 counts on two-pass chrV subgraphs of complete paths split by
# collinearity with S288C (shared_step_frac of paths.tsv). Usage: D=... 16-y176-site-subsets.sh (on lambda01)
set -euxo pipefail
export TZ=MST7
D=${D:-/scratch/guarracino/tmp/impg-paper/indels}; S=$(dirname "$(readlink -f "$0")"); O=$D/y176/site; T=$O/chrV/paths.tsv
IMPG=${IMPG:-$D/bin/impg-77172f9/target/release/impg}; TIME=/gnu/store/3lmipky5pi3xvc2y37i1ck3g7rpymq9j-time-1.10/bin/time
REF='S288C#0#chrV'
log() { echo "[$(date '+%F %T %Z')] $*" >&2; }
lv0_summary() { grep -v '^#' "$1" | awk -F'\t' '$8 ~ /(^|;)LV=0(;|$)/ {n++; l = length($4); if (l > m) {m = l; p = $2; a = split($5, x, ",")}} END {printf "%d LV=0 records, longest REF %d bp at POS %d with %d ALT\n", n, m, p, a}'; }
awk -F'\t' 'NR > 1 && $13 == "True" && $14 == "True" && $6 >= 0.5 {print $1}' "$T" > "$O/sub/complete-shared50.txt"
awk -F'\t' 'NR > 1 && $13 == "True" && $14 == "True" && $6 >= 0.9 {print $1}' "$T" > "$O/sub/complete-shared90.txt"
awk -F'\t' 'NR > 1 && $6 >= 0.5 {print $1}' "$T" > "$O/sub/all-shared50.txt"
for s in complete-shared50 complete-shared90 all-shared50; do
  ( python3 "$S/subgfa.py" "$D/y176/chrV/impg.gfa" "$O/sub/$s.txt" "$O/sub/$s.gfa"
    $TIME -f '%e\t%M' -o "$O/sub/$s.vcf.time" "$IMPG" gfa2vcf -g "$O/sub/$s.gfa" -r "$REF" -o "$O/sub/$s.vcf" -t 16 > "$O/sub/$s.gfa2vcf.log" 2>&1
    log "subgraph $s: $(wc -l < "$O/sub/$s.txt") paths, gfa2vcf $(tr '\t' ' ' < "$O/sub/$s.vcf.time") (s, kB), $(grep -vc '^#' "$O/sub/$s.vcf") records, $(lv0_summary "$O/sub/$s.vcf")" ) &
done
wait; log "end 16-y176-site-subsets"; touch "$O/done16"
