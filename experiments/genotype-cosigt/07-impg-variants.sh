#!/usr/bin/env bash
# Run impg genotype-infer with one build and one set of extra options on the 9 samples (BBF 2/5/10/30X, AIS public reads,
# positive controls AIS and S288C at 10/30X), with the yeast12 settings of 01-positive-control.sh, then score with
# genotype_score.py (0.001 identity rule) and genotype_qv.py (edit-distance QV, as in COSIGT).
# Usage: 07-impg-variants.sh NAME IMPG_BINARY [EXTRA genotype-infer OPTIONS...]   (run on lambda01, pinned to cores 0-31)
set -euxo pipefail
source /mnt/nvme3n1/guarracino/impg-paper/yeast235/scripts/config.sh
NAME=$1; BIN=$2; shift 2
G=/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/genotype-check
W=$G/variants/$NAME
Y=$ROOT/analysis/yeast12/genotype
PFA=$ROOT/input/yeast12-cer.fa
PANEL=$ROOT/syng/yeast12-cer/yeast12-cer.syng
T=$W/steps.tsv
mkdir -p "$W"
log "start variant $NAME: impg $BIN ($("$BIN" --version)), extra options: $*"
spec=""
for s in sim.2 sim.5 sim.10 sim.30 sra.AIS pos.AIS.10 pos.AIS.30 pos.S288C.10 pos.S288C.30; do
  d=$Y; [ "${s:0:4}" = pos. ] && d=$G/posctl
  timed "$T" "$s.infer" "$BIN" genotype-infer -a "$PANEL" -p "$d/$s.pack" --gaf "$d/$s.gaf" --partitions "$Y/partitions.ref-first.bed" --ploidy 2 --stitch beam --switch-penalty 20 \
    "$@" --emit-mosaic "$W/$s.mosaic.tsv" --sequence-files "$PFA" -t "$THREADS" -O "$W/$s.calls.tsv" > "$W/$s.infer.log" 2>&1
  log "$s: $(grep -vc '^#' "$W/$s.calls.tsv") calls, $(grep -vc '^#' "$W/$s.mosaic.tsv") mosaic rows, $(grep -c 'NO_CALL' "$W/$s.calls.tsv") NO_CALL rows"
  t="BBF#1,BBF#2"; case $s in sra.AIS|pos.AIS.*) t="AIS#1,AIS#2";; pos.S288C.*) t="S288C#0,S288C#0";; esac
  spec+="$s=$W/$s.mosaic.tsv=$t "
done
timed "$T" score python3 -I "$G/scripts/genotype_score.py" "$IMPG" "$Y/eval/aln/alignments.paf" "$Y/eval/eval.impg" "$Y/eval.fa" "$Y/panel.haplotypes.txt" "$W/score" "$spec" > "$W/score.log" 2>&1
timed "$T" qv "$G/mamba/envs/qv/bin/python" -I "$G/scripts/genotype_qv.py" "$IMPG" "$Y/eval/aln/alignments.paf" "$Y/eval/eval.impg" "$Y/eval.fa" "$Y/panel.haplotypes.txt" "$W/qv" "$spec" > "$W/qv.log" 2>&1
log "end variant $NAME"
