#!/usr/bin/env bash
# Coordinator, 2026-12-11: the refine step of the gene regions uses impg main >= 6ac82b0 (#415 joint search of both
# edges, #412 homolog-axis merge). This replaces <set>.refined.bed by the PAF refine of 13-refine-compare.sh with 6ac82b0
# (same settings as 02-regions.sh), keeps the previous BED as <set>.refined.0e25462.bed, and genotypes the regions whose
# window changed with every tool: COSIGT genotyping and truth shards named <set>.geno.5 / <set>.truth.5, the graph path,
# and impg (both settings rerun on the whole set; previous outputs kept as impg/<set>.{new,old}.0e25462).
# Usage: 15-regions-6ac82b0.sh SET CORES_COSIGT CORES_OTHER   (lambda01)
set -euxo pipefail
source "$(dirname "$0")/config.sh"
SET=$1; D=$W/regions; R=$W/refine-6ac82b0
[ -f "$D/$SET.refined.0e25462.bed" ] || cp "$D/$SET.refined.bed" "$D/$SET.refined.0e25462.bed"
grep -v '^#' "$R/$SET.paf.refine.tsv" | awk -F'\t' -v OFS='\t' '{c = $1; sub(/^S288C#0#/, "", c); print c, $2, $3, $4}' | sort -k1,1V -k2,2n > "$D/$SET.refined.bed"
dup=$(cut -f1-3 "$D/$SET.refined.bed" | sort | uniq -d | wc -l); log "$SET refined (6ac82b0): $dup duplicated intervals"; [ "$dup" = 0 ]
awk 'NR == FNR {old[$0]; next} !($0 in old)' "$D/$SET.refined.0e25462.bed" "$D/$SET.refined.bed" > "$D/$SET.changed.6ac82b0.bed"
n=$(wc -l < "$D/$SET.changed.6ac82b0.bed"); log "$SET: $n of $(wc -l < "$D/$SET.refined.bed") windows changed by 6ac82b0: $(cut -f4 "$D/$SET.changed.6ac82b0.bed" | paste -sd' ')"
[ "$n" -gt 0 ] || exit 0
python3 -I - "$D/$SET.refined.bed" "$SET.refined.6ac82b0" >> "$D/regions.stats.tsv" <<'PY'
import sys, statistics
L = sorted(int(l.split('\t')[2]) - int(l.split('\t')[1]) for l in open(sys.argv[1]))
iv = sorted((l.split('\t')[0], int(l.split('\t')[1]), int(l.split('\t')[2])) for l in open(sys.argv[1]))
cov = 0; cur = None
for c, s, e in iv:
    if cur and cur[0] == c and s <= cur[2]: cur[2] = max(cur[2], e)
    else:
        if cur: cov += cur[2] - cur[1]
        cur = [c, s, e]
cov += cur[2] - cur[1]
print(f'{sys.argv[2]}\t{len(L)}\t{L[0]}\t{int(statistics.median(L))}\t{L[-1]}\t{cov}\t{sum(x < 10000 for x in L)}')
PY
bash "$S/flanks.sh" "$D/$SET.changed.6ac82b0.bed" "$D/$SET.changed.6ac82b0.flanks.tsv" 2> "$D/$SET.changed.6ac82b0.flanks.log"
log "$SET changed regions, COSIGT flank test: $(tail -n +2 "$D/$SET.changed.6ac82b0.flanks.tsv" | cut -f1,2 | paste -sd' ')"
# flank test table of the new set: unchanged regions from the 0e25462 table, changed ones from the new test
[ -f "$D/$SET.refined.0e25462.flanks.tsv" ] || cp "$D/$SET.refined.flanks.tsv" "$D/$SET.refined.0e25462.flanks.tsv"
{ head -1 "$D/$SET.refined.0e25462.flanks.tsv"; awk -F'\t' 'NR == FNR {k[$1 "_" $2 "_" $3]; next} FNR > 1 && ($1 in k)' "$D/$SET.refined.bed" "$D/$SET.refined.0e25462.flanks.tsv"; tail -n +2 "$D/$SET.changed.6ac82b0.flanks.tsv"; } > "$D/$SET.refined.flanks.tsv"
[ "$(tail -n +2 "$D/$SET.refined.flanks.tsv" | wc -l)" = "$(wc -l < "$D/$SET.refined.bed")" ] || { log "flank table rows differ from the regions"; exit 1; }
for k in geno truth; do
  t=cosigt; [ "$k" = truth ] && t=graph
  nohup bash "$S/04-cosigt-run.sh" "$SET.$k.5" "$D/$SET.changed.6ac82b0.bed" "$t" "$2" > "$W/cosigt-$SET.$k.5.log" 2>&1 &
  echo "$!" > "$W/cosigt-$SET.$k.5.pid"; sleep 20
done
cut -f1-3 "$D/$SET.changed.6ac82b0.bed" | while read -r c s e; do
  bash "$S/graph_region.sh" "$SET" "$c" "$s" "$e" "$W/impg-58263f5/target/release/impg" > "$W/graph/$SET/${c}_${s}_${e}.log" 2>&1
done
for v in new old; do [ -d "$W/impg/$SET.$v.0e25462" ] || mv "$W/impg/$SET.$v" "$W/impg/$SET.$v.0e25462"; done
bash "$S/05-impg.sh" "$SET.new" "$D/$SET.refined.bed" "$3"
bash "$S/05-impg.sh" "$SET.old" "$D/$SET.refined.bed" "$3" --min-span-fraction 0.8 --min-anchor-ratio 0
echo 0 > "$W/impg/$SET.6ac82b0.done"
log "end $SET 6ac82b0 regions (COSIGT shards $SET.geno.5 and $SET.truth.5 run in the background)"
