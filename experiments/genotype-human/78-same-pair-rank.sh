#!/usr/bin/env bash
# Same-pair analysis (78-same-pair-list.py rows): rerun impg genotype cos with --top-n 100000 (every pair ranked) for --node-weight none
# and sqrt-idf on the packs of 75-idf-run.sh, so we can read the rank and cosine of the cosigt.fair pair. Run on the node of TOOL.
# Usage: 78-same-pair-rank.sh TOOL LIST.tsv
set -euxo pipefail
export TZ=America/Phoenix; log() { echo "[$(date -Is)] $*" >&2; }
TOOL=$1; LIST=$2; L=/scratch/guarracino/tmp/impg-paper/holdout; I=$L/idf; B=$I/wrap-impg; O=$I/rank/$TOOL
mkdir -p "$O"; log "start $TOOL on $(hostname -s): $(awk -v t="$TOOL" '$1 == t' "$LIST" | wc -l) rows, binary md5 $(md5sum < "$I/bin/impg" | cut -c1-8)"
awk -v t="$TOOL" '$1 == t {print $2, $3}' "$LIST" | while read -r r s; do
  for v in none sqrt-idf; do
    taskset -c 24-31 "$B" genotype cos --graph "$L/run/$TOOL/$r/g.gfa" -p "$I/$TOOL/$r/$s.pack.tsv" --ploidy 2 --top-n 100000 \
      --graph-contribution-model length-normalized --node-weight "$v" -t 8 2> "$O/$r.$s.$v.log" | grep -v '^#' | cut -f1,4,9 | gzip > "$O/$r.$s.$v.tsv.gz"
  done
  log "$r $s: $(zcat "$O/$r.$s.none.tsv.gz" | wc -l) ranked pairs"
done
log "end $TOOL: $(ls "$O"/*.sqrt-idf.tsv.gz | wc -l) sqrt-idf rankings"
