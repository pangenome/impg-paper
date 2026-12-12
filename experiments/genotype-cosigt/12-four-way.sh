#!/usr/bin/env bash
# Per-region comparison of impg d98a430, impg old default (PR #399 a38babd, span 0.8, no anchor ratio), impg new default
# (0e25462, PR #406: span 0.3, anchor ratio 0.02) and COSIGT on the 284 regions of all.bed, with p2_part3 and p50 replaced by
# the regions COSIGT can build (experiments/genotype-candidates/adjusted.bed: chrII:346893-349196, chrIX:39787-100178).
# impg calls: genome-wide genotype-infer windows for the 282 unchanged regions, `genotype-infer -r` for the 2 adjusted ones
# (old and new: experiments/genotype-candidates 06-regions.sh; d98a430: 06-impg-regions.sh here). COSIGT calls: cosigt-runs/all
# and syncmer-k/regions/cosigt-adjusted.
# Phase a: score A (genotype_score.py) and fourway.py. Phase qv: truth graphs on four.bed (11-cosigt-truth.sh) and the
# COSIGT-defined QV (cosigt_qv.sh).
# Usage: 12-four-way.sh a|qv   (lambda01, cores 0-31)
set -euxo pipefail
source /mnt/nvme3n1/guarracino/impg-paper/yeast235/scripts/config.sh
PHASE=$1
G=/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/genotype-check
SK=$ROOT/ci-tmp/syncmer-k
Y=$ROOT/analysis/yeast12/genotype
F=$G/fourway
ADJ=$G/scripts/adjusted.bed
NEW=$SK/impg-0e25462/target/release/impg
D98=$ROOT/impg-d98a430/target/release/impg
S="sim.2 sim.5 sim.10 sim.30 sra.AIS pos.AIS.10 pos.AIS.30 pos.S288C.10 pos.S288C.30"
mkdir -p "$F"
log "start four-way phase $PHASE"
if [ "$PHASE" = a ]; then
  [ "$(git -C "$SK/impg-0e25462" rev-parse --short=7 HEAD)" = 0e25462 ] || { log "$NEW is not built from 0e25462"; exit 1; }
  [ -f "$G/variants/new-0e25462/score/summary.tsv" ] || bash "$G/scripts/07-impg-variants.sh" new-0e25462 "$NEW"
  for s in $S; do   # same calls as the genotype-candidates sweep at span 0.3, ratio 0.02?
    a=$(grep -v '^#' "$G/variants/new-0e25462/$s.calls.tsv" | md5sum | cut -c1-32); b=$(grep -v '^#' "$SK/cand/s0.3_r0.02/$s.calls.tsv" | md5sum | cut -c1-32)
    log "$s: 0e25462 defaults vs sweep s0.3_r0.02 calls: $([ "$a" = "$b" ] && echo identical || echo DIFFERENT)"
  done
  [ -s "$G/impg-regions/d98a430-adjusted/sim.30.mosaic.tsv" ] || bash "$G/scripts/06-impg-regions.sh" d98a430-adjusted "$ADJ" "$D98"
  awk -F'\t' '$4 != "p2_part3" && $4 != "p50"' "$G/scripts/all.bed" | cat - "$ADJ" | sort -k1,1V -k2,2n > "$F/four.bed"
  log "four.bed: $(wc -l < "$F/four.bed") regions ($(grep -c _adj "$F/four.bed") adjusted)"
  awk '{print "S288C#0#" $1 ":" $2 "-" $3}' "$F/four.bed" > "$F/four.keys"
  for t in d98a430 old new cosigt; do
    mkdir -p "$F/mosaic/$t"
    for s in $S; do   # awk, not grep, picks the header lines: COSIGT mosaics have none
      case $t in
        d98a430) gw=$Y/$s.mosaic.tsv; [ "${s:0:4}" = pos. ] && gw=$G/posctl/$s.mosaic.tsv; rg=$G/impg-regions/d98a430-adjusted/$s.mosaic.tsv ;;
        old) gw=$G/variants/pr/$s.mosaic.tsv; rg=$SK/regions/impg-old/$s.mosaic.tsv ;;
        new) gw=$G/variants/new-0e25462/$s.mosaic.tsv; rg=$SK/regions/impg-new/$s.mosaic.tsv ;;
        cosigt) gw=$G/cosigt-runs/all/mosaic/$s.tsv; rg=$SK/regions/cosigt-adjusted/mosaic/$s.tsv ;;
      esac
      { awk '/^#/' "$gw"; awk -F'\t' 'NR == FNR {k[$1]; next} !/^#/ && ($3 ":" $4 "-" $5) in k' "$F/four.keys" "$gw"; awk '!/^#/' "$rg"; } > "$F/mosaic/$t/$s.tsv"
      log "$t $s: $(grep -vc '^#' "$F/mosaic/$t/$s.tsv") mosaic rows, $(grep -v '^#' "$F/mosaic/$t/$s.tsv" | awk -F'\t' '{print $3 ":" $4 "-" $5}' | sort -u | wc -l) regions with a call ($(grep -vc '^#' "$rg") rows from $rg)"
    done
    [ -f "$F/score-$t/score/summary.tsv" ] || bash "$G/scripts/09-score-regions.sh" "$F/score-$t" "$F/mosaic/$t/SAMPLE.tsv"
  done
  python3 -I "$G/scripts/fourway.py" "$F/four.bed" "$F/fourway" impg_d98a430="$F/score-d98a430/score/windows.tsv" impg_old="$F/score-old/score/windows.tsv" \
    impg_new="$F/score-new/score/windows.tsv" cosigt="$F/score-cosigt/score/windows.tsv"
  for t in d98a430 old new; do
    python3 -I "$G/scripts/agreement.py" "impg_$t" "$F/score-$t/score/windows.tsv" cosigt "$F/score-cosigt/score/windows.tsv" "$F/agreement.$t.tsv" > "$F/agreement.$t.summary.tsv"
  done
elif [ "$PHASE" = qv ]; then
  [ -s "$F/four.bed" ] || { log "run phase a first"; exit 1; }
  [ -d "$G/cosigt-runs/truth-four/benchmarks.1" ] || bash "$G/scripts/11-cosigt-truth.sh" truth-four "$F/four.bed"
  R2="$G/cosigt-runs/all/results,$SK/regions/cosigt-adjusted/results"
  bash "$G/scripts/cosigt_qv.sh" "$G/qv-cosigt/four" "$F/four.bed" "$R2" truth-four impg_d98a430="$F/mosaic/d98a430/SAMPLE.tsv" \
    impg_old="$F/mosaic/old/SAMPLE.tsv" impg_new="$F/mosaic/new/SAMPLE.tsv" cosigt="cosigt:$R2"
else
  log "unknown phase $PHASE"; exit 1
fi
log "end four-way phase $PHASE"
