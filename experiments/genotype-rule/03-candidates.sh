#!/usr/bin/env bash
# Every spanning-mode candidate copy of every region before the span and anchor-ratio filters: impg genotype cos -r REGION
# --min-span-fraction 0 --min-anchor-ratio 0 --candidate-top-k 0 --ploidy 1 --emit-report on the k=63 index (no top-k cut, so
# the report lists every copy; ploidy 1 keeps the combination search to one cosine per copy) (the candidates do not depend on the pack;
# the pack of pos.S288C.30 is given because the command needs one). Writes $R/cand/SET/candidates.tsv:
# region, path, start, end, strand, anchors, span_fraction.
# Usage: 03-candidates.sh SET BIN
set -euxo pipefail
source "$(dirname "$0")/config.sh"
SET=$1; BIN=$2; O=$R/cand/$SET; mkdir -p "$O/report"
BED=$GG/regions/$SET.refined.bed
log "start candidates $SET: $BIN ($("$BIN" --version)), regions $BED ($(wc -l < "$BED"))"
printf 'region\tpath\tstart\tend\tstrand\tanchors\tspan_fraction\n' > "$O/candidates.tsv"
while IFS=$'\t' read -r c s e _; do
  r=${c}_${s}_${e}
  taskset -c "$CORES" "$BIN" genotype cos -a "$K/yeast12-cer.k63.syng" -p "$K/pos.S288C.30.pack" -r "S288C#0#$c:$s-$e" --top-n 1 --candidate-top-k 0 --ploidy 1 \
    --min-span-fraction 0 --min-anchor-ratio 0 --emit-report "$O/report/$r.tsv" -O "$O/report/$r.cos.tsv" 2> "$O/report/$r.log"
  awk -F'\t' -v OFS='\t' -v r="$r" '/^#section/ {sec = $2; next} sec == "candidates" && $1 != "candidate_index" {print r, $2, $4, $5, $6, $7, $8}' "$O/report/$r.tsv" >> "$O/candidates.tsv"
done < "$BED"
log "end candidates $SET: $(($(wc -l < "$O/candidates.tsv") - 1)) candidates in $(tail -n +2 "$O/candidates.tsv" | cut -f1 | sort -u | wc -l) regions"
