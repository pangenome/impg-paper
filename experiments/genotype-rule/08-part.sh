#!/usr/bin/env bash
# One impg setting on the 284 partition regions of experiments/genotype-cosigt (results/four.bed), as its 12-four-way.sh
# made the impg columns: genome-wide genotype-infer on partitions.ref-first.bed (yeast12-cer SYNG index, packs of
# analysis/yeast12/genotype and genotype-check/posctl) for the 282 unchanged regions, `genotype-infer -r` on the k=63 index
# for the 2 adjusted regions (genotype-candidates/06-regions.sh); IMPG_EXP_* variables in the environment select a rule.
# Then score A (genotype_score.py) and the COSIGT-defined QV (cosigt_qv.py with the truth graphs and COSIGT results of
# genotype-check, read only). Writes $R/part/NAME/.
# Usage: 08-part.sh NAME BIN [EXTRA genotype-infer OPTIONS...]
set -euxo pipefail
source "$(dirname "$0")/config.sh"
NAME=$1; BIN=$2; shift 2
O=$R/part/$NAME; F=$G/fourway; SK=$ROOT/ci-tmp/syncmer-k; PANEL=$ROOT/syng/yeast12-cer/yeast12-cer.syng
EDLIB=$G/containers/edlib_1.2.7.sif; R2="$G/cosigt-runs/all/results,$SK/regions/cosigt-adjusted/results"
N=$(taskset -c "$CORES" nproc)
mkdir -p "$O/mosaic" "$O/B"
log "start partition set $NAME: $BIN ($("$BIN" --version)), environment $(env | grep '^IMPG_EXP_' | paste -sd' ' || [ $? = 1 ]), options $*, cores $CORES"
awk '{print "S288C#0#" $1 ":" $2 "-" $3}' "$F/four.bed" > "$O/four.keys"
spec=""; qspec=""
for s in $SAMPLES; do
  d=$Y; [ "${s:0:4}" = pos. ] && d=$G/posctl
  timed "$O/steps.tsv" "$s.infer" taskset -c "$CORES" "$BIN" genotype-infer -a "$PANEL" -p "$d/$s.pack" --gaf "$d/$s.gaf" --partitions "$Y/partitions.ref-first.bed" --ploidy 2 --stitch beam --switch-penalty 20 \
    "$@" --emit-mosaic "$O/$s.gw.mosaic.tsv" --sequence-files "$PFA" -t "$N" -O "$O/$s.gw.calls.tsv" > "$O/$s.gw.log" 2>&1
  : > "$O/$s.adj.mosaic.tsv"
  while IFS=$'\t' read -r c st en lab; do
    taskset -c "$CORES" "$BIN" genotype-infer -a "$K/yeast12-cer.k63.syng" -p "$K/$s.pack" --gaf "$K/$s.gaf" -r "S288C#0#$c:$st-$en" --ploidy 2 --stitch beam --switch-penalty 20 "$@" \
      --emit-mosaic "$O/$s.$lab.mosaic.tsv" --sequence-files "$PFA" -t "$N" -O "$O/$s.$lab.calls.tsv" > "$O/$s.$lab.log" 2>&1 || {
      rc=$?; grep -q "no PASS local calls" "$O/$s.$lab.log" || { log "$s $lab: impg exited $rc: $(tail -2 "$O/$s.$lab.log")"; exit "$rc"; }; log "$s $lab: NO_CALL"; continue; }
    grep -v '^#' "$O/$s.$lab.mosaic.tsv" | awk -F'\t' -v OFS='\t' -v lab="$lab" '{$2 = lab; print}' >> "$O/$s.adj.mosaic.tsv"
  done < "$G/scripts/adjusted.bed"
  { awk '/^#/' "$O/$s.gw.mosaic.tsv"; awk -F'\t' 'NR == FNR {k[$1]; next} !/^#/ && ($3 ":" $4 "-" $5) in k' "$O/four.keys" "$O/$s.gw.mosaic.tsv"; cat "$O/$s.adj.mosaic.tsv"; } > "$O/mosaic/$s.tsv"
  log "$s: $(grep -vc '^#' "$O/mosaic/$s.tsv") mosaic rows, $(grep -v '^#' "$O/mosaic/$s.tsv" | awk -F'\t' '{print $3 ":" $4 "-" $5}' | sort -u | wc -l) of 284 regions with a call"
  spec+="$s=$O/mosaic/$s.tsv=$(truth_of "$s") "; qspec+="impg=$s=$O/mosaic/$s.tsv "
done
timed "$O/steps.tsv" scoreA taskset -c "$CORES" python3 -I "$G/scripts/genotype_score.py" "$IMPG" "$Y/eval/aln/alignments.paf" "$Y/eval/eval.impg" "$Y/eval.fa" "$Y/panel.haplotypes.txt" "$O/A" "$spec" > "$O/A.log" 2>&1
timed "$O/steps.tsv" B.prepare python3 -I "$G/scripts/cosigt_qv.py" prepare "$G/qv-cosigt/four/flipped" "$R2" "$F/four.bed" "$PFA" "$O/B" $qspec 2> "$O/B/prepare.log"
timed "$O/steps.tsv" B.compute_qv taskset -c "$CORES" apptainer exec -B "$G" -B "$R" "$EDLIB" bash -c "set -euo pipefail; xargs -P $N -L 1 sh -c 'q=\$(/opt/compute_qv \"\$0\" \"\$1\"); printf \"%s\t%s\t%s\n\" \"\$0\" \"\$1\" \"\$q\"' < '$O/B/pairs.tsv' > '$O/B/qv.tsv'"
[ "$(wc -l < "$O/B/qv.tsv")" = "$(wc -l < "$O/B/pairs.tsv")" ] || { log "qv.tsv has $(wc -l < "$O/B/qv.tsv") rows for $(wc -l < "$O/B/pairs.tsv") pairs"; exit 1; }
timed "$O/steps.tsv" B.assemble python3 -I "$G/scripts/cosigt_qv.py" assemble "$O/B" 2> "$O/B/assemble.log"
log "end partition set $NAME"
echo 0 > "$O/done"
