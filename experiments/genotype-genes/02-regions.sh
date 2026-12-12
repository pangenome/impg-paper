#!/usr/bin/env bash
# Task 2 and 3: the two region sets, refined with impg refine, their length distributions, and COSIGT's flank test before
# and after refinement.
# 1. complex_genes.py: curated complex genes with a reason each (YGOB ohnologs from download/ygob/Pillars.tab).
# 2. regions.py: gene windows of >= 10 kb (all.literal.bed, all.pre.bed, complex.pre.bed).
# 3. impg refine with COSIGT's settings (rules/refine.smk: -d 200000 --span-bp 1000 --pansn-mode haplotype
#    --extension-step 10000, default --max-extension 0.5) on the yeast12 FastGA PAF restricted to the 7 panel haplotypes
#    (impg refine does not read .syng yet), impg 0e25462.
# 4. flanks.sh on the sets before and after refinement.
# Usage: 02-regions.sh   (lambda01; CORES = taskset core list)
set -euxo pipefail
source "$(dirname "$0")/config.sh"
D=$W/regions; mkdir -p "$D"
log "start regions: genes $W/genes/genes.S288C.tsv, impg $IMPG_NEW ($("$IMPG_NEW" --version)), PAF $FASTGA_PAF"
md5sum "$W/download/ygob/Pillars.tab" >&2
taskset -c "$CORES" "$G/mamba/envs/qv/bin/python" -I "$S/complex_genes.py" "$SGD_GFF" "$W/genes/genes.S288C.tsv" "$PFA.fai" "$W/download/ygob/Pillars.tab" "$D/complex.genes.tsv" 2> "$D/complex_genes.log"
grep -v ' skipped$' "$D/complex_genes.log" >&2
python3 -I "$S/regions.py" "$W/genes/genes.S288C.tsv" "$PFA.fai" "$D/complex.genes.tsv" "$D" 2> "$D/regions.log"; cat "$D/regions.log" >&2
cut -f1 "$PFA.fai" > "$D/panel.contigs.txt"
[ -s "$D/fastga.impg" ] || timed "$D/steps.tsv" index taskset -c "$CORES" "$IMPG_NEW" index -a "$FASTGA_PAF" -i "$D/fastga.impg" -t 8 > "$D/index.log" 2>&1
for set in all complex; do
  timed "$D/steps.tsv" "refine.$set" taskset -c "$CORES" "$IMPG_NEW" refine -a "$FASTGA_PAF" -i "$D/fastga.impg" -b "$D/$set.pre.bed" -d 200000 --span-bp 1000 --pansn-mode haplotype \
    --extension-step 10000 --subset-sequence-list "$D/panel.contigs.txt" --support-output "$D/$set.support.bed" -t 8 > "$D/$set.refine.tsv" 2> "$D/$set.refine.log"
  [ "$(grep -vc '^#' "$D/$set.refine.tsv")" = "$(wc -l < "$D/$set.pre.bed")" ] || { log "$set: refine wrote $(grep -vc '^#' "$D/$set.refine.tsv") rows for $(wc -l < "$D/$set.pre.bed") regions"; exit 1; }
  # region BEDs: plain chromosome names (COSIGT), name = label; refined regions are made unique (refine can extend two regions to the same interval)
  grep -v '^#' "$D/$set.refine.tsv" | awk -F'\t' -v OFS='\t' '{c = $1; sub(/^S288C#0#/, "", c); print c, $2, $3, $4}' | sort -k1,1V -k2,2n > "$D/$set.refined.bed"
  sed 's/^S288C#0#//' "$D/$set.pre.bed" | sort -k1,1V -k2,2n > "$D/$set.pre.plain.bed"
  log "$set refine: $(grep -v '^#' "$D/$set.refine.tsv" | awk -F'\t' '$7 + $8 > 0' | wc -l) of $(wc -l < "$D/$set.pre.bed") regions extended; support before/after histogram $(grep -v '^#' "$D/$set.refine.tsv" | awk -F'\t' '{print $5 ">" $6}' | sort | uniq -c | awk '{print $2 ":" $1}' | paste -sd' ')"
  dup=$(cut -f1-3 "$D/$set.refined.bed" | sort | uniq -d | wc -l); log "$set refined: $dup duplicated intervals"; [ "$dup" = 0 ]
  python3 -I - "$D/$set.refined.bed" "$set.refined" >> "$D/regions.stats.tsv" <<'PY'
import sys, statistics
rows = [l.split('\t') for l in open(sys.argv[1])]
L = sorted(int(r[2]) - int(r[1]) for r in rows)
iv, cov = sorted((r[0], int(r[1]), int(r[2])) for r in rows), 0
cur = None
for c, s, e in iv:
    if cur and cur[0] == c and s <= cur[2]: cur[2] = max(cur[2], e)
    else:
        if cur: cov += cur[2] - cur[1]
        cur = [c, s, e]
cov += cur[2] - cur[1]
print(f'{sys.argv[2]}\t{len(L)}\t{L[0]}\t{statistics.median(L)}\t{L[-1]}\t{cov}\t{sum(1 for x in L if x < 10000)}')
PY
  for stage in pre.plain refined; do bash "$S/flanks.sh" "$D/$set.$stage.bed" "$D/$set.$stage.flanks.tsv" 2> "$D/$set.$stage.flanks.log"; tail -1 "$D/$set.$stage.flanks.log" >&2; done
done
column -t "$D/regions.stats.tsv" >&2
log "end regions"
