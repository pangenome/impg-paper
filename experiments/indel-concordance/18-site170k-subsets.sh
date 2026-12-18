#!/usr/bin/env bash
# Which paths make the 170 kb LV=0 site of impg 32933b8 (S288C chrV:80,768-251,170)? impg gfa2vcf (same impg) on subgraphs of
# the chrV graph induced by path subsets (subgfa.py), dropping the paths that sitepaths.py finds non-collinear in the window
# (YPS138, CBS432: 81.4 <-> 143.4 kb; CBS432, AIC: 135.9 <-> 177.2 kb; CIH contig ends and 118.5 <-> 135.9 kb hops).
# Usage: 18-site170k-subsets.sh SCRIPTDIR [THREADS]   (on octopus11, after 17-site170k.sh). Output: $W/sub/*.vcf, $W/subsets.tsv
set -euxo pipefail
export TZ=CET-1
S=$(readlink -f "$1"); T=${2:-16}
W=/scratch/guarracino/tmp/impg-paper/site170k; B=/moosefs/guarracino/tools/impg-main-32933b8/impg; GFA=$W/in/impg32933b8.gfa
log() { echo "[$(date '+%F %T %Z')] $*" >&2; }
mkdir -p "$W/sub"; cd "$W/sub"
log "start: $($B --version), $(cat /moosefs/guarracino/tools/impg-main-32933b8/BUILD.txt), graph $GFA ($(md5sum < "$GFA" | cut -c1-12))"
awk -F'\t' '$1 == "P" {print $2}' "$GFA" > all.txt
grep -v -e '^YPS138#' -e '^CBS432#' all.txt > noYPS138-CBS432.txt
grep -v -e '^AIC#' -e '^CBS432#' all.txt > noAIC-CBS432.txt
grep -v '^CIH#' all.txt > noCIH.txt
grep -v -e '^YPS138#' -e '^CBS432#' -e '^AIC#' -e '^CIH#' all.txt > noYPS138-CBS432-AIC-CIH.txt
for s in ABA YPS138 AIS CBS432 AIC IFO1802 CR85 ZP591 CIH; do grep -v "^$s#" all.txt > "no$s.txt"; done
printf 'subset\tpaths\trecords\tlv0\tlv0_max_ref\tlv0_max_pos\twin_lv0_max_ref\twin_lv0_max_pos\n' > ../subsets.tsv
for f in *.txt; do
  s=${f%.txt}
  python3 -I "$S/subgfa.py" "$GFA" "$f" "$s.gfa" 2> "$s.subgfa.log"
  $B gfa2vcf -g "$s.gfa" -r S288C#0#chrV -o "$s.vcf" -t "$T" > "$s.gfa2vcf.log" 2>&1
  grep -v '^#' "$s.vcf" | awk -F'\t' -v s="$s" -v np="$(wc -l < "$f")" '{n++} $8 ~ /(^|;)LV=0(;|$)/ {z++; l = length($4); if (l > m) {m = l; p = $2}
    if ($2 <= 251170 && $2 + l - 1 >= 80768 && l > wm) {wm = l; wp = $2}} END {printf "%s\t%d\t%d\t%d\t%d\t%d\t%d\t%d\n", s, np, n, z, m, p, wm, wp}' >> ../subsets.tsv
  log "$s: $(tail -1 ../subsets.tsv)"
done
column -t ../subsets.tsv >&2
log "end"
