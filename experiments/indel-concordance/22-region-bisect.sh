#!/usr/bin/env bash
# Which impg commit between a39d01a and 32933b8 drops the indels of the Fig. 3e region graphs? Builds the region graphs of
# REGIONS (default ENA ACT1) with impg BIN, the commands of fig3-impg-main/run.sh (FastGA PAF, -d 10k, -o gfa --deterministic),
# extra query options in EXTRA (e.g. "--poa-scoring 5,4,6,2,24,1"), then vg deconstruct -P S288C -a, impg gfa2vcf (same BIN) and vcftypes.py.
# Usage: [REGIONS='ENA ACT1'] [EXTRA=...] 22-region-bisect.sh SCRIPTDIR TAG BIN [THREADS]   (on octopus11). Output: $W/TAG/types.tsv
set -euxo pipefail
export TZ=CET-1
S=$(readlink -f "$1"); TAG=$2; B=$3; T=${4:-16}; REGIONS=${REGIONS:-ENA ACT1}; EXTRA=${EXTRA:-}
W=/scratch/guarracino/tmp/impg-paper/bisect-region; G=/gnu/store/3yj1pbygmz3zd31lgxqgbbxadihmbrfj-profile/bin
log() { echo "[$(date '+%F %T %Z')] $*" >&2; }
O=$W/$TAG; mkdir -p "$O"; cd "$W"
export PATH=$(dirname "$B"):$PATH   # query -o gfa realigns the region sequences with the FastGA, ALNtoPAF next to impg
log "start $TAG: $($B --version), $(cat "$(dirname "$B")/BUILD.txt" 2>/dev/null || echo 'no BUILD.txt'), extra '$EXTRA', regions $REGIONS, threads $T"
md5sum in/fastga.none.paf in/yeast12nd.fa >&2
[ -s "$O/fastga.impg" ] || $B index -a in/fastga.none.paf -i "$O/fastga.impg" --sequence-files in/yeast12nd.fa -f -t "$T" > "$O/index.log" 2>&1
for r in $REGIONS; do
  read -r ctg a b < <(awk -v r="$r" '$4 == r {print $1, $2, $3}' in/candidates.bed)
  p=$O/$r
  # shellcheck disable=SC2086
  (cd "$O" && $B query -a "$W/in/fastga.none.paf" -i "$O/fastga.impg" --sequence-files "$W/in/yeast12nd.fa" -r "$ctg:$a-$b" -d 10k -o gfa --deterministic --force-large-region $EXTRA -O "$p" -t "$T" > "$p.gfa.log" 2>&1)
  log "$TAG $r: $(grep -c '^S' "$p.gfa") S, $(awk '$1 == "S" {l += length($3)} END {print l}' "$p.gfa") bp, $(grep -c '^P' "$p.gfa") P, md5 $(md5sum < "$p.gfa" | cut -c1-8)"
  $G/vg deconstruct -P S288C -a -t "$T" "$p.gfa" > "$p.vg-all.vcf" 2> "$p.vg-all.log"
  rp=$(awk -F'\t' '$1 == "P" && index($2, "S288C#") == 1 {print $2; exit}' "$p.gfa")
  $B gfa2vcf -g "$p.gfa" -r "$rp" -o "$p.gfa2vcf.vcf" -t "$T" > "$p.gfa2vcf.log" 2>&1
done
python3 -I "$S/vcftypes.py" "$O"/*.vg-all.vcf "$O"/*.gfa2vcf.vcf | sed "s#$O/##" | awk -v t="$TAG" 'BEGIN {OFS = "\t"} {print (NR == 1 ? "tag" : t), $0}' > "$O/types.tsv"
column -t "$O/types.tsv" >&2
log "end $TAG"
