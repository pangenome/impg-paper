#!/usr/bin/env bash
# impg genotype-infer on a region set, all 9 samples, one call per sample with --target-bed (every region typed
# independently), k=63 SYNG index, packs and GAFs of experiments/syncmer-k, ploidy 2, beam stitching, switch penalty 20
# (settings of genotype-cosigt and genotype-candidates), plus EXTRA options. Timed per sample (wall, peak RSS).
# Mosaic column 2 is set to the region label (chrom_start_end), the key COSIGT uses.
# Usage: 05-impg.sh NAME REGIONS.bed CORES [EXTRA genotype-infer OPTIONS...]   (REGIONS.bed with plain chromosome names)
set -euxo pipefail
source "$(dirname "$0")/config.sh"
NAME=$1; BED=$2; CPUS=$3; shift 3
O=$W/impg/$NAME; mkdir -p "$O"
N=$(taskset -c "$CPUS" nproc)
awk -v OFS='\t' '{print "S288C#0#" $1, $2, $3, $1 "_" $2 "_" $3}' "$BED" > "$O/targets.bed"
log "start impg $NAME: $IMPG_NEW ($("$IMPG_NEW" --version)), options: $*, regions $BED ($(wc -l < "$BED")), cores $CPUS ($N)"
for s in $SAMPLES; do
  timed "$O/steps.tsv" "$s.infer" taskset -c "$CPUS" "$IMPG_NEW" genotype-infer -a "$K/yeast12-cer.k63.syng" -p "$K/$s.pack" --gaf "$K/$s.gaf" --target-bed "$O/targets.bed" \
    --ploidy 2 --stitch beam --switch-penalty 20 "$@" --emit-mosaic "$O/$s.raw.mosaic.tsv" --sequence-files "$PFA" -t "$N" -O "$O/$s.calls.tsv" > "$O/$s.infer.log" 2>&1
  awk -F'\t' -v OFS='\t' '/^#/ {next} {print $1, $3 "_" $4 "_" $5, $3, $4, $5, $6, $7, $8, $9}' "$O/$s.raw.mosaic.tsv" | sed 's/S288C#0#\(chr[^_]*_\)/\1/' > "$O/$s.mosaic.tsv"
  log "$s: $(grep -vc '^#' "$O/$s.calls.tsv") call rows, $(grep -c 'NO_CALL' "$O/$s.calls.tsv") NO_CALL, $(cut -f2 "$O/$s.mosaic.tsv" | sort -u | wc -l) of $(wc -l < "$BED") regions in the mosaic"
done
log "end impg $NAME"
