#!/usr/bin/env bash
# impg PR #463 (07f94a0: sqrt-idf falls back to the unweighted cosine when the weighted sample is zero) on the Fig. 4 inputs of run.sh:
# genotype-infer with the default weight, same packs, GAFs, partitions and command; scored against the draft truth as rescore12nd.sh.
# Per sample: NO_CALL windows, fallback warnings, call rows that differ from 22ea631 sqrt-idf. lambda01, cores 64-127. Usage: fallback.sh
# Merged main (user 2026-12-21): C=9d150ec OUT=r464 fallback.sh (impg main 9d150ec, #463 and #464; edge features on by default with --gaf).
set -euxo pipefail
source /mnt/nvme3n1/guarracino/impg-paper/yeast235/scripts/config.sh
CORES=64-127
C=${C:-07f94a0}; IMPG=$ROOT/impg-$C/target/release/impg; IMPG0=$ROOT/impg-d98a430/target/release/impg
G=$ROOT/analysis/yeast12nd/genotype; W=$ROOT/analysis/yeast12/genotype-22ea631; F=$W/${OUT:-fallback}; T=$F/steps.tsv
PFA=$ROOT/input/yeast12-cer.fa; PANEL=$W/syng/yeast12-cer.syng
SAMPLES="sim.2 sim.5 sim.10 sim.30 sra.AIS"
mkdir -p "$F"
log "start fallback: impg $IMPG ($("$IMPG" --version)), commit $(git -C "$ROOT/impg-$C" rev-parse HEAD), out $F, cores $CORES, threads $THREADS"
for s in $SAMPLES; do
  timed "$T" "infer.$s" taskset -c $CORES "$IMPG" genotype-infer -a "$PANEL" -p "$W/$s.pack" --gaf "$W/$s.gaf" --partitions "$W/partitions.ref-first.bed" --ploidy 2 --stitch beam --switch-penalty 20 \
    --emit-mosaic "$F/$s.mosaic.tsv" --sequence-files "$PFA" -t "$THREADS" -O "$F/$s.calls.tsv" > "$F/$s.infer.log" 2>&1
  log "$s: $(grep -vc '^#' "$F/$s.calls.tsv") calls, NO_CALL $(grep -c NO_CALL "$F/$s.calls.tsv") (22ea631 sqrt-idf $(grep -c NO_CALL "$W/sqrt-idf/$s.calls.tsv"), none $(grep -c NO_CALL "$W/none/$s.calls.tsv")), fallback warnings $(awk '/ranking with the unweighted cosine/ {n++} END {print n + 0}' "$F/$s.infer.log"), call rows not in 22ea631 sqrt-idf $(awk '/^#/ {next} NR == FNR {a[$0]; next} !($0 in a) {n++} END {print n + 0}' "$W/sqrt-idf/$s.calls.tsv" "$F/$s.calls.tsv")"
done
timed "$T" score taskset -c $CORES python3 -I "$HERE/genotype_score.py" "$IMPG0" "$G/eval/aln/alignments.paf" "$G/eval/eval.impg" "$G/eval.fa" "$G/panel.haplotypes.txt" "$F/score12nd" \
  "$(for s in $SAMPLES; do t="$HELDOUT#1,$HELDOUT#2"; [ "${s%%.*}" = sra ] && t="$SRA_STRAIN#1,$SRA_STRAIN#2"; printf '%s=%s=%s ' "$s" "$F/$s.mosaic.tsv" "$t"; done)" > "$F/score12nd.log" 2>&1
log "fallback: $(cut -f1,14 "$F/score12nd/summary.tsv" | tail -n +2 | tr '\n' ' '); 22ea631 sqrt-idf: $(cut -f1,14 "$W/sqrt-idf/score12nd/summary.tsv" | tail -n +2 | tr '\n' ' ')"
echo 0 > "$F/done"
log "end fallback"
