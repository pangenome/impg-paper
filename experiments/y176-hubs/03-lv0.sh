#!/usr/bin/env bash
# impg gfa2vcf (impg 4c9ab4f) on one GFA, then the LV=0 (outermost) records: count, longest REF and its span.
# Usage: W=... 03-lv0.sh <gfa> <outprefix>   (on lambda01); writes <outprefix>.vcf, .lv0.txt
set -euxo pipefail
export TZ=MST7
W=${W:-/scratch/guarracino/tmp/impg-paper/y176-hubs}; G=$1; O=$2; IMPG=$W/impg-4c9ab4f/target/release/impg; REF='S288C#0#chrV'
TIME=/gnu/store/3lmipky5pi3xvc2y37i1ck3g7rpymq9j-time-1.10/bin/time
log() { echo "[$(date '+%F %T %Z')] $*" >&2; }
log "start 03-lv0: $G"
$TIME -f '%e\t%M' -o "$O.vcf.time" "$IMPG" gfa2vcf -g "$G" -r "$REF" -o "$O.vcf" -t 16 > "$O.gfa2vcf.log" 2>&1
grep -v '^#' "$O.vcf" | awk -F'\t' -v g="$G" '{n++} $8 ~ /(^|;)LV=0(;|$)/ {z++; l = length($4); if (l > m) {m = l; p = $2; a = split($5, x, ",")}}
  END {printf "%s\t%d records\t%d LV=0\tlongest LV=0 REF %d bp at POS %d (end %d) with %d ALT\n", g, n, z, m, p, p + m - 1, a}' > "$O.lv0.txt"
log "gfa2vcf $(tr '\t' ' ' < "$O.vcf.time") (s, peak kB): $(cat "$O.lv0.txt")"
