#!/usr/bin/env bash
# Why the LV=0 site of the 176-haplotype chrV graphs is chromosome-wide.
# Part a: site.py (per-path collinearity, reference revisits, off-reference components, tips, cut model) on the y176
#   two-pass and one-pass graphs and on the yeast12nd chrV graph (control: 29,374 LV=0 records).
# Part b: impg gfa2vcf on subgraphs of the two-pass graph induced by path subsets (no code change), LV=0 counts.
# Usage: D=... 15-y176-site.sh   (on lambda01); writes $D/y176/site/; done-file $D/y176/site/done
set -euxo pipefail
export TZ=MST7
D=${D:-/scratch/guarracino/tmp/impg-paper/indels}; S=$(dirname "$(readlink -f "$0")"); O=$D/y176/site
IMPG=${IMPG:-$D/bin/impg-77172f9/target/release/impg}; Y12=/mnt/nvme3n1/guarracino/impg-paper/yeast235/analysis/yeast12nd/graph/chrV
TIME=/gnu/store/3lmipky5pi3xvc2y37i1ck3g7rpymq9j-time-1.10/bin/time; export PATH=/gnu/store/3yj1pbygmz3zd31lgxqgbbxadihmbrfj-profile/bin:$PATH
REF='S288C#0#chrV'
log() { echo "[$(date '+%F %T %Z')] $*" >&2; }
longest_lv0() { grep -v '^#' "$1" | awk -F'\t' '$8 ~ /(^|;)LV=0(;|$)/ && length($4) > m {m = length($4); p = $2} END {print p}'; }
lv0_summary() { grep -v '^#' "$1" | awk -F'\t' '$8 ~ /(^|;)LV=0(;|$)/ {n++; l = length($4); if (l > m) {m = l; p = $2; a = split($5, x, ",")}} END {printf "%d LV=0 records, longest REF %d bp at POS %d with %d ALT\n", n, m, p, a}'; }
log "part a: site.py"
for g in "chrV $D/y176/chrV/impg.gfa $D/y176/chrV/impg.lv0.vcf" "chrV-p700 $D/y176/chrV-p700/impg.gfa $D/y176/chrV-p700/impg.lv0.vcf" "yeast12nd $Y12/impg.gfa $Y12/impg.vcf"; do
  set -- $g; P=$(longest_lv0 "$3"); log "$1: $(lv0_summary "$3"); explaining POS $P"
  python3 "$S/site.py" "$2" "$3" "$REF" "$P" "$O/$1" 2> "$O/$1.site.log" &
done
wait; cat "$O"/*.site.log >&2
log "part b: subgraphs of the two-pass graph"
T=$O/chrV/paths.tsv; mkdir -p "$O/sub"
awk -F'\t' 'NR > 1 {print $1}' "$T" > "$O/sub/all.txt"
awk -F'\t' 'NR > 1 && $13 == "True" && $14 == "True" {print $1}' "$T" > "$O/sub/complete.txt"
{ echo "$REF"; awk -F'\t' -v r="$REF" 'NR > 1 && !($13 == "True" && $14 == "True") && $1 != r {print $1}' "$T"; } > "$O/sub/fragmented.txt"
{ echo "$REF"; awk -F'\t' -v r="$REF" 'NR > 1 && $13 == "True" && $14 == "True" && $1 != r && $6 > m {m = $6; p = $1} END {print p}' "$T"; } > "$O/sub/ref+best.txt"
for s in all complete fragmented ref+best; do
  ( python3 "$S/subgfa.py" "$D/y176/chrV/impg.gfa" "$O/sub/$s.txt" "$O/sub/$s.gfa"
    $TIME -f '%e\t%M' -o "$O/sub/$s.vcf.time" "$IMPG" gfa2vcf -g "$O/sub/$s.gfa" -r "$REF" -o "$O/sub/$s.vcf" -t 16 > "$O/sub/$s.gfa2vcf.log" 2>&1
    log "subgraph $s: $(wc -l < "$O/sub/$s.txt") paths, gfa2vcf $(tr '\t' ' ' < "$O/sub/$s.vcf.time") (s, kB), $(grep -vc '^#' "$O/sub/$s.vcf") records, $(lv0_summary "$O/sub/$s.vcf")" ) &
done
wait
log "end 15-y176-site"; touch "$O/done"
