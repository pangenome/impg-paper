#!/usr/bin/env bash
# genotype-infer with the build's defaults on the 9 samples, with the inputs of experiments/genotype-candidates (k=63 SYNG
# index, packs and GAFs of experiments/syncmer-k, the k=63 partitions partitions.ref-first.bed), then score A
# (genotype_score.py).
# Usage: 02-infer.sh TAG IMPG_BINARY THREADS   (lambda01, pinned with taskset by the caller)
set -euxo pipefail
source /mnt/nvme3n1/guarracino/impg-paper/yeast235/scripts/config.sh
TAG=$1; BIN=$2; TH=$3
K=$ROOT/ci-tmp/syncmer-k/k63
G=$ROOT/ci-tmp/genotype-check
Y=$ROOT/analysis/yeast12/genotype
PFA=$ROOT/input/yeast12-cer.fa
PANEL=$K/yeast12-cer.k63.syng
PARTS=$Y/partitions.ref-first.bed
W=$ROOT/ci-tmp/genotype-allrows/$TAG
T=$W/steps.tsv
rm -rf "$W"; mkdir -p "$W"
log "start $TAG: impg $BIN ($("$BIN" --version)), panel $PANEL, packs and GAFs from $K, partitions $PARTS ($(wc -l < "$PARTS") rows), threads $TH, cores $(taskset -cp $$)"
spec=""
for s in sim.2 sim.5 sim.10 sim.30 sra.AIS pos.AIS.10 pos.AIS.30 pos.S288C.10 pos.S288C.30; do
  timed "$T" "$s.infer" "$BIN" genotype-infer -a "$PANEL" -p "$K/$s.pack" --gaf "$K/$s.gaf" --partitions "$PARTS" --ploidy 2 --stitch beam --switch-penalty 20 \
    --emit-mosaic "$W/$s.mosaic.tsv" --sequence-files "$PFA" -t "$TH" -O "$W/$s.calls.tsv" > "$W/$s.infer.log" 2>&1
  log "$s: $(grep -vc '^#' "$W/$s.calls.tsv") calls, $(grep -v '^#' "$W/$s.calls.tsv" | cut -f3-5 | sort -u | wc -l) distinct windows, $(grep -vc '^#' "$W/$s.mosaic.tsv") mosaic rows, $(grep -c 'NO_CALL' "$W/$s.calls.tsv") NO_CALL rows; partition reader: $(grep 'rows on the first row' "$W/$s.infer.log" | sed 's/.*\] //' || echo 'no reader log line (build before the fix)')"
  t="BBF#1,BBF#2"; case $s in sra.AIS|pos.AIS.*) t="AIS#1,AIS#2";; pos.S288C.*) t="S288C#0,S288C#0";; esac
  spec+="$s=$W/$s.mosaic.tsv=$t "
done
timed "$T" score python3 -I "$G/scripts/genotype_score.py" "$IMPG" "$Y/eval/aln/alignments.paf" "$Y/eval/eval.impg" "$Y/eval.fa" "$Y/panel.haplotypes.txt" "$W/score" "$spec" > "$W/score.log" 2>&1
cat "$W/score/summary.tsv" >&2
log "end $TAG"
