#!/usr/bin/env bash
# impg genotype-infer on a gene region set (complex: 111, all: 1,053; experiments/genotype-genes regions/SET.refined.bed),
# all 9 samples, exactly as genotype-genes/05-impg.sh (k=63 SYNG index, one --target-bed call per sample, ploidy 2, beam
# stitching, switch penalty 20) with binary BIN and EXTRA options. Writes $R/infer/SET.NAME/SAMPLE.{calls,mosaic}.tsv.
# Usage: 02-infer-genes.sh NAME SET BIN [EXTRA genotype-infer OPTIONS...]
set -euxo pipefail
source "$(dirname "$0")/config.sh"
NAME=$1; SET=$2; BIN=$3; shift 3
BED=$GG/regions/$SET.refined.bed; O=$R/infer/$SET.$NAME; mkdir -p "$O"
N=$(taskset -c "$CORES" nproc)
awk -v OFS='\t' '{print "S288C#0#" $1, $2, $3, $1 "_" $2 "_" $3}' "$BED" > "$O/targets.bed"
log "start infer $SET.$NAME: $BIN ($("$BIN" --version)), options: $*, regions $BED ($(wc -l < "$BED")), cores $CORES ($N)"
for s in $SAMPLES; do
  timed "$O/steps.tsv" "$s.infer" taskset -c "$CORES" "$BIN" genotype-infer -a "$K/yeast12-cer.k63.syng" -p "$K/$s.pack" --gaf "$K/$s.gaf" --target-bed "$O/targets.bed" \
    --ploidy 2 --stitch beam --switch-penalty 20 "$@" --emit-mosaic "$O/$s.raw.mosaic.tsv" --sequence-files "$PFA" -t "$N" -O "$O/$s.calls.tsv" > "$O/$s.infer.log" 2>&1
  awk -F'\t' -v OFS='\t' '/^#/ {next} {print $1, $3 "_" $4 "_" $5, $3, $4, $5, $6, $7, $8, $9}' "$O/$s.raw.mosaic.tsv" | sed 's/S288C#0#\(chr[^_]*_\)/\1/' > "$O/$s.mosaic.tsv"
  log "$s: $(grep -vc '^#' "$O/$s.calls.tsv") call rows, $(grep -c 'NO_CALL' "$O/$s.calls.tsv" || [ $? = 1 ]) NO_CALL, $(cut -f2 "$O/$s.mosaic.tsv" | sort -u | wc -l) of $(wc -l < "$BED") regions in the mosaic"
done
log "end infer $SET.$NAME"
