#!/usr/bin/env bash
# impg genotype-infer on the same regions as a COSIGT run, same packs/GAFs as experiments/yeast235/08-genotype.sh (read
# mapping is genome-wide, once per sample, timed there), same settings (ploidy 2, beam stitching, switch penalty 20), one
# region per call with -r S288C#0#<chrom>:<start>-<end>, timed with /usr/bin/time -v. Writes a mosaic per sample.
# A region where impg stops with "no PASS local calls" (no candidate passed) is logged as NO_CALL; any other error stops.
# Usage: 06-impg-regions.sh NAME REGIONS.bed IMPG_BINARY [EXTRA genotype-infer OPTIONS...]   (lambda01, cores 0-31)
set -euxo pipefail
source /mnt/nvme3n1/guarracino/impg-paper/yeast235/scripts/config.sh
NAME=$1; BED=$2; BIN=$3; shift 3
W=/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/genotype-check
Y=$ROOT/analysis/yeast12/genotype
PANEL=$ROOT/syng/yeast12-cer/yeast12-cer.syng
O=$W/impg-regions/$NAME
mkdir -p "$O"
log "start impg regions $NAME: $BIN ($("$BIN" --version)), options: $*, regions $BED"
printf 'sample\tregion\twall_s\tmax_rss_kib\n' > "$O/time.tsv"
for s in sim.2 sim.5 sim.10 sim.30 sra.AIS pos.AIS.10 pos.AIS.30 pos.S288C.10 pos.S288C.30; do
  d=$Y; [ "${s:0:4}" = pos. ] && d=$W/posctl
  : > "$O/$s.mosaic.tsv"
  grep -v '^#' "$BED" | while IFS=$'\t' read -r c st en lab rest; do
    r=S288C#0#$c:$st-$en
    rc=0; /usr/bin/time -v -o "$O/$s.$lab.time" "$BIN" genotype-infer -a "$PANEL" -p "$d/$s.pack" --gaf "$d/$s.gaf" -r "$r" --ploidy 2 --stitch beam --switch-penalty 20 "$@" \
      --emit-mosaic "$O/$s.$lab.mosaic.tsv" --sequence-files "$ROOT/input/yeast12-cer.fa" -t "$THREADS" -O "$O/$s.$lab.calls.tsv" > "$O/$s.$lab.log" 2>&1 || rc=$?
    printf '%s\t%s\t%s\t%s\n' "$s" "$lab" "$(awk -F': ' '/Elapsed/ {split($2, t, ":"); print (length(t) == 3 ? t[1] * 3600 + t[2] * 60 + t[3] : t[1] * 60 + t[2])}' "$O/$s.$lab.time")" "$(awk -F': ' '/Maximum resident/ {print $2}' "$O/$s.$lab.time")" >> "$O/time.tsv"
    if [ "$rc" -ne 0 ]; then
      grep -q "no PASS local calls" "$O/$s.$lab.log" || { log "$s $r: impg exited $rc: $(tail -2 "$O/$s.$lab.log")"; exit "$rc"; }
      log "$s $r: NO_CALL ($(grep -o 'no PASS local calls.*' "$O/$s.$lab.log" | head -1))"; continue
    fi
    grep -v '^#' "$O/$s.$lab.mosaic.tsv" | awk -F'\t' -v OFS='\t' -v lab="$lab" '{$2 = lab; print}' >> "$O/$s.mosaic.tsv"
    log "$s $r: $(grep -v '^#' "$O/$s.$lab.calls.tsv" | cut -f10 | paste -sd' '), $(tail -1 "$O/time.tsv" | cut -f3,4)"
  done
done
log "end impg regions $NAME"
