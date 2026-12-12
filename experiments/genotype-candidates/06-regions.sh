#!/usr/bin/env bash
# impg genotype-infer on single regions (-r S288C#0#chrom:start-end), one call per region and sample, with the k=63 index,
# packs and GAFs of experiments/syncmer-k, ploidy 2, beam stitching, switch penalty 20, plus EXTRA options; mosaic rows
# labelled with the region label. A region where impg reports "no PASS local calls" is logged as NO_CALL; any other error stops.
# Usage: 06-regions.sh NAME REGIONS.bed IMPG [EXTRA genotype-infer OPTIONS...]   (lambda01, pinned by the caller)
set -euxo pipefail
source /mnt/nvme3n1/guarracino/impg-paper/yeast235/scripts/config.sh
NAME=$1; BED=$2; BIN=$3; shift 3
SK=$ROOT/ci-tmp/syncmer-k; K=$SK/k63
O=$SK/regions/impg-$NAME
mkdir -p "$O"
log "start impg regions $NAME: $BIN ($("$BIN" --version)), options: $*, regions $BED"
printf 'sample\tregion\twall_s\tmax_rss_kib\n' > "$O/time.tsv"
for s in sim.2 sim.5 sim.10 sim.30 sra.AIS pos.AIS.10 pos.AIS.30 pos.S288C.10 pos.S288C.30; do
  : > "$O/$s.mosaic.tsv"
  while IFS=$'\t' read -r c st en lab; do
    r=S288C#0#$c:$st-$en; rc=0
    /usr/bin/time -f '%e\t%M' -o "$O/$s.$lab.time" "$BIN" genotype-infer -a "$K/yeast12-cer.k63.syng" -p "$K/$s.pack" --gaf "$K/$s.gaf" -r "$r" --ploidy 2 --stitch beam --switch-penalty 20 "$@" \
      --emit-mosaic "$O/$s.$lab.mosaic.tsv" --sequence-files "$ROOT/input/yeast12-cer.fa" -t "$THREADS" -O "$O/$s.$lab.calls.tsv" > "$O/$s.$lab.log" 2>&1 || rc=$?
    printf '%s\t%s\t%s\n' "$s" "$lab" "$(tail -1 "$O/$s.$lab.time")" >> "$O/time.tsv"
    if [ "$rc" -ne 0 ]; then
      grep -q "no PASS local calls" "$O/$s.$lab.log" || { log "$s $r: impg exited $rc: $(tail -2 "$O/$s.$lab.log")"; exit "$rc"; }
      log "$s $r: NO_CALL"; continue
    fi
    grep -v '^#' "$O/$s.$lab.mosaic.tsv" | awk -F'\t' -v OFS='\t' -v lab="$lab" '{$2 = lab; print}' >> "$O/$s.mosaic.tsv"
    log "$s $r: $(grep -v '^#' "$O/$s.$lab.calls.tsv" | cut -f10 | paste -sd' ')"
  done < "$BED"
done
log "end impg regions $NAME"
