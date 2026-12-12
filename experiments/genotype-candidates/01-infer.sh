#!/usr/bin/env bash
# One candidate-discovery setting: impg genotype-infer with --min-span-fraction SPAN and --min-anchor-ratio RATIO on the 9
# samples, reusing the k=63 SYNG index, packs and GAFs of experiments/syncmer-k (impg map and syng are unchanged between
# db9b71d and the tested build), the k=63 partitions and the options of genotype-cosigt/07-impg-variants.sh; then score A
# (genotype_score.py) and impg genotype cos --emit-report on the two example windows.
# Usage: 01-infer.sh SPAN RATIO IMPG_BINARY THREADS [TAG]   (lambda01, pinned with taskset by the caller; TAG names a re-run)
set -euxo pipefail
source /mnt/nvme3n1/guarracino/impg-paper/yeast235/scripts/config.sh
SPAN=$1; RATIO=$2; BIN=$3; TH=$4; TAG=${5:-}
SK=$ROOT/ci-tmp/syncmer-k
K=$SK/k63
G=$ROOT/ci-tmp/genotype-check
Y=$ROOT/analysis/yeast12/genotype
PFA=$ROOT/input/yeast12-cer.fa
PANEL=$K/yeast12-cer.k63.syng
W=$SK/cand/s${SPAN}_r${RATIO}${TAG:+_$TAG}
T=$W/steps.tsv
rm -rf "$W"; mkdir -p "$W"
log "start span $SPAN ratio $RATIO: impg $BIN ($("$BIN" --version)), panel $PANEL, packs and GAFs from $K, threads $TH, cores $(taskset -cp $$)"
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
for ex in pos.AIS.30=S288C#0#chrVII:441094-500182=ais pos.S288C.30=S288C#0#chrII:35932-100160=paralog; do
  IFS='=' read -r s r name <<< "$ex"
  "$BIN" genotype cos -a "$PANEL" -p "$K/$s.pack" -r "$r" --ploidy 2 --top-n 1 --min-span-fraction "$SPAN" --min-anchor-ratio "$RATIO" --emit-report "$W/example.$name.report.tsv" -t 1 > "$W/example.$name.cos.tsv" 2> "$W/example.$name.cos.log"
  log "example $name $r ($s): candidates $(awk -F'\t' '$1 == "#section" {sec = $2; next} sec == "candidates" && $1 != "candidate_index" {printf "%s anchors %s span %s; ", $3, $7, $8}' "$W/example.$name.report.tsv")"
done
log "end span $SPAN ratio $RATIO"
