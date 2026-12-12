#!/usr/bin/env bash
# Cost of impg align against the number of haplotypes, to estimate scrap135-outgroups (176 haplotypes). Subsets are nested:
# the 12 yeast12 haplotypes plus the first N-12 of the other 164 haplotypes of scrap135-outgroups.fa in a fixed random order.
# Usage: 06-scaling.sh "N1 N2 ..." "NAME|flags" ...   (on lambda01). Writes $W/scaling.tsv (run() columns) and per run
# $W/scaling/NAME.N/{align.log,paf.*.tsv,paf.bytes}; the PAF itself is removed after paf_stats.py.
set -euxo pipefail
source "$(dirname "$0")/config.sh"
SRC=$ROOT/input/scrap135-outgroups.fa; SC=$W/scaling; T=$W/scaling.tsv; sizes=$1; shift
mkdir -p "$SC/input"
cut -d'#' -f1,2 "$SRC.fai" | uniq | grep -vxF -f "$ROOT/input/yeast12.haplotypes.txt" \
  | shuf --random-source=<(openssl enc -aes-256-ctr -pass pass:hapseeds -nosalt < /dev/zero 2> /dev/null) > "$SC/input/order.txt"
log "other haplotypes: $(wc -l < "$SC/input/order.txt") (expected 164)"
[ "$(wc -l < "$SC/input/order.txt")" -eq 164 ]
for n in $sizes; do
  f=$SC/input/sub$n.fa
  [ -s "$f.fai" ] && continue
  { cat "$ROOT/input/yeast12.haplotypes.txt"; head -n $((n - 12)) "$SC/input/order.txt"; } > "$SC/input/sub$n.haplotypes.txt"
  awk -F'\t' 'NR == FNR {k[$1]; next} {split($1, a, "#"); if ((a[1] "#" a[2]) in k) print $1}' "$SC/input/sub$n.haplotypes.txt" "$SRC.fai" > "$SC/input/sub$n.contigs.txt"
  samtools faidx "$SRC" -r "$SC/input/sub$n.contigs.txt" > "$f"; samtools faidx "$f"
  grep -F -f <(sed 's/$/\t/' "$SC/input/sub$n.haplotypes.txt") "$ROOT/input/scrap135-outgroups.species.tsv" > "$SC/input/sub$n.species.tsv"
  log "sub$n: $(cut -d'#' -f1,2 "$f.fai" | uniq | wc -l) haplotypes, $(wc -l < "$f.fai") contigs, $(awk '{s += $2} END {print s}' "$f.fai") bp, species: $(cut -f2 "$SC/input/sub$n.species.tsv" | sort | uniq -c | tr -s ' ' | paste -sd,)"
  [ "$(wc -l < "$SC/input/sub$n.species.tsv")" -eq "$n" ]
done
for cfgflags in "$@"; do
  cfg=${cfgflags%%|*}; flags=${cfgflags#*|}
  for n in $sizes; do
    O=$SC/$cfg.$n; rm -rf "$O"; mkdir -p "$O"
    run "$T" "$cfg.$n.align" "$IMPG" align --sequence-files "$SC/input/sub$n.fa" --format paf --aligner fastga --sparsify none \
      -o "$O/aln" --temp-dir "$W/tmp" -t "$THREADS" -v 2 $flags > "$O/align.log" 2>&1
    P=$O/aln/alignments.paf
    stat -c %s "$P" > "$O/paf.bytes"
    log "$cfg $n: $(wc -l < "$P") records, $(cat "$O/paf.bytes") bytes, $(grep -m1 -o 'k-mer frequency [0-9]*' "$O/align.log")"
    python3 -I "$W/scripts/paf_stats.py" "$P" "$SC/input/sub$n.species.tsv" "$SC/input/sub$n.fa.fai" "$O/paf"
    rm -f "$P"
  done
done
log "scaling done"
