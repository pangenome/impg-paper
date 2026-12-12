#!/usr/bin/env bash
# One masking rule: impg genotype-infer with the 0e25462 defaults written out (span 0.3, ratio 0.02) on the 9 samples, with
# the k=63 SYNG index, packs and GAFs and the options of genotype-candidates/01-infer.sh, then score A (genotype_score.py).
# RULE is passed to the experimental build as IMPG_MASK_RULE (all | anchor:X | span:S | hap); a released build ignores it.
# Usage: 01-infer.sh NAME IMPG_BINARY RULE THREADS [SPAN RATIO]   (lambda01, pinned with taskset by the caller)
set -euxo pipefail
source /mnt/nvme3n1/guarracino/impg-paper/yeast235/scripts/config.sh
NAME=$1; BIN=$2; RULE=$3; TH=$4; SPAN=${5:-0.3}; RATIO=${6:-0.02}
K=$ROOT/ci-tmp/syncmer-k/k63
G=$ROOT/ci-tmp/genotype-check
Y=$ROOT/analysis/yeast12/genotype
PFA=$ROOT/input/yeast12-cer.fa
PANEL=$K/yeast12-cer.k63.syng
W=$ROOT/ci-tmp/genotype-mask/runs/$NAME
T=$W/steps.tsv
rm -rf "$W"; mkdir -p "$W"
export IMPG_MASK_RULE=$RULE
log "start $NAME: impg $BIN ($("$BIN" --version)), IMPG_MASK_RULE=$RULE, span $SPAN ratio $RATIO, panel $PANEL, threads $TH, cores $(taskset -cp $$)"
spec=""
for s in sim.2 sim.5 sim.10 sim.30 sra.AIS pos.AIS.10 pos.AIS.30 pos.S288C.10 pos.S288C.30; do
  timed "$T" "$s.infer" "$BIN" genotype-infer -a "$PANEL" -p "$K/$s.pack" --gaf "$K/$s.gaf" --partitions "$Y/partitions.ref-first.bed" --ploidy 2 --stitch beam --switch-penalty 20 \
    --min-span-fraction "$SPAN" --min-anchor-ratio "$RATIO" --emit-mosaic "$W/$s.mosaic.tsv" --sequence-files "$PFA" -t "$TH" -O "$W/$s.calls.tsv" > "$W/$s.infer.log" 2>&1
  log "$s: $(grep -vc '^#' "$W/$s.calls.tsv") calls, $(grep -vc '^#' "$W/$s.mosaic.tsv") mosaic rows, $(grep -c 'NO_CALL' "$W/$s.calls.tsv") NO_CALL rows"
  t="BBF#1,BBF#2"; case $s in sra.AIS|pos.AIS.*) t="AIS#1,AIS#2";; pos.S288C.*) t="S288C#0,S288C#0";; esac
  spec+="$s=$W/$s.mosaic.tsv=$t "
done
timed "$T" score python3 -I "$G/scripts/genotype_score.py" "$IMPG" "$Y/eval/aln/alignments.paf" "$Y/eval/eval.impg" "$Y/eval.fa" "$Y/panel.haplotypes.txt" "$W/score" "$spec" > "$W/score.log" 2>&1
cat "$W/score/summary.tsv" >&2
log "end $NAME"
