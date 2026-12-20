#!/usr/bin/env bash
# Yeast12 Fig. 4 inputs, SYNG path: genotype-infer of the prototype proto/syng-cn-edges (impg 22ea631 + 523c1d7) in four variants:
# 0 = sqrt-idf (main default), a = sqrt-idf-copy, b = sqrt-idf + --edge-features, ab = sqrt-idf-copy + --edge-features.
# Same packs, GAFs, partitions and command as run.sh; 0 must equal run.sh's sqrt-idf calls. Scores as run.sh. lambda01, cores 64-127.
set -euxo pipefail
source /mnt/nvme3n1/guarracino/impg-paper/yeast235/scripts/config.sh
CORES=64-127
P=$ROOT/impg-cn-edges.bin   # prototype binary
IMPG0=$ROOT/impg-d98a430/target/release/impg
G0=$ROOT/analysis/yeast12/genotype; W=$ROOT/analysis/yeast12/genotype-22ea631; V=$W/variants; T=$V/steps.tsv
PFA=$ROOT/input/yeast12-cer.fa; PANEL=$W/syng/yeast12-cer.syng
SAMPLES="sim.2 sim.5 sim.10 sim.30 sra.AIS"
mkdir -p "$V"
log "start variants: prototype $P md5 $(md5sum < "$P" | cut -c1-8), out $V"
for x in 0:sqrt-idf: a:sqrt-idf-copy: b:sqrt-idf:--edge-features ab:sqrt-idf-copy:--edge-features; do
  IFS=: read -r name wt fl <<< "$x"; mkdir -p "$V/$name"
  for s in $SAMPLES; do
    timed "$T" "infer.$name.$s" taskset -c $CORES "$P" genotype-infer -a "$PANEL" -p "$W/$s.pack" --gaf "$W/$s.gaf" --partitions "$W/partitions.ref-first.bed" --ploidy 2 --stitch beam --switch-penalty 20 \
      --node-weight "$wt" $fl --emit-mosaic "$V/$name/$s.mosaic.tsv" --sequence-files "$PFA" -t "$THREADS" -O "$V/$name/$s.calls.tsv" > "$V/$name/$s.infer.log" 2>&1
    log "$name $s: $(grep -vc '^#' "$V/$name/$s.calls.tsv") calls, $(grep -c NO_CALL "$V/$name/$s.calls.tsv") NO_CALL"
  done
  timed "$T" "score.$name" taskset -c $CORES python3 -I "$HERE/genotype_score.py" "$IMPG0" "$G0/eval/aln/alignments.paf" "$G0/eval/eval.impg" "$G0/eval.fa" \
    "$G0/panel.haplotypes.txt" "$V/$name/score" "$(for s in $SAMPLES; do t="$HELDOUT#1,$HELDOUT#2"; [ "${s%%.*}" = sra ] && t="$SRA_STRAIN#1,$SRA_STRAIN#2"; printf '%s=%s=%s ' "$s" "$V/$name/$s.mosaic.tsv" "$t"; done)" > "$V/$name/score.log" 2>&1
done
for s in $SAMPLES; do e=0; cmp -s <(grep -v '^#' "$V/0/$s.calls.tsv") <(grep -v '^#' "$W/sqrt-idf/$s.calls.tsv") || e=$?; log "check $s: prototype 0 vs 22ea631 sqrt-idf call rows, cmp exit $e"; done
echo 0 > "$V/done"
log "end variants"
