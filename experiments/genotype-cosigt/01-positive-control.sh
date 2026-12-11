#!/usr/bin/env bash
# Positive control for impg genotype-infer: reads simulated from panel haplotypes, so the truth is in the panel.
# Samples: pos.AIS.D (AIS#1 + AIS#2, a diploid of the panel) and pos.S288C.D (S288C#0 twice, homozygous), D = 10, 30.
# Same reads model (wgsim 2x150, insert 400 +- 50, error 0.001, no mutations), same map/partition/genotype-infer settings
# and same scoring (genotype_score.py on the yeast12 eval alignment) as experiments/yeast235/08-genotype.sh.
# Usage: 01-positive-control.sh SCORE_SCRIPT   (run on lambda01, pinned to cores 0-31)
set -euxo pipefail
source /mnt/nvme3n1/guarracino/impg-paper/yeast235/scripts/config.sh
SCORE=$1
W=/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/genotype-check/posctl
Y=$ROOT/analysis/yeast12/genotype
PFA=$ROOT/input/yeast12-cer.fa
PANEL=$ROOT/syng/yeast12-cer/yeast12-cer.syng
T=$W/steps.tsv
mkdir -p "$W"
log "start positive control: impg $IMPG, panel $PANEL, partitions $Y/partitions.ref-first.bed, score $SCORE"
for h in AIS#1 AIS#2 S288C#0; do
  grep "^$h#" "$PFA.fai" | cut -f1 | samtools faidx "$PFA" -r /dev/stdin > "$W/${h/\#/.}.fa"; samtools faidx "$W/${h/\#/.}.fa"
  log "$h: $(wc -l < "$W/${h/\#/.}.fa.fai") contigs, $(awk '{s += $2} END {print s}' "$W/${h/\#/.}.fa.fai") bp"
done
samples=()
for d in 10 30; do
  for spec in AIS:AIS.1:AIS.2 S288C:S288C.0:S288C.0; do
    IFS=: read -r name h1 h2 <<< "$spec"; s=pos.$name.$d; samples+=("$s")
    i=0
    for h in $h1 $h2; do
      i=$((i + 1)); L=$(awk '{s += $2} END {print s}' "$W/$h.fa.fai"); N=$((d * L / 600))
      "$TOOLS/wgsim" -S "$d$i" -e 0.001 -r 0 -R 0 -X 0 -h -N "$N" -1 150 -2 150 -d 400 -s 50 "$W/$h.fa" "$W/$s.h$i.1.fq" "$W/$s.h$i.2.fq" > /dev/null 2> "$W/$s.h$i.wgsim.log"
      log "$s haplotype $i from $h: $L bp, $N read pairs, seed $d$i"
    done
    cat "$W/$s".h[12].[12].fq > "$W/$s.fq"; rm "$W/$s".h[12].[12].fq
  done
done
for s in "${samples[@]}"; do
  timed "$T" "$s.map.pack" "$IMPG" map -a "$PANEL" -q "$W/$s.fq" -o pack -O "$W/$s.pack" -t "$THREADS" > "$W/$s.map.pack.log" 2>&1
  timed "$T" "$s.map.gaf" "$IMPG" map -a "$PANEL" -q "$W/$s.fq" -o gaf -O "$W/$s.gaf" -t "$THREADS" > "$W/$s.map.gaf.log" 2>&1
  timed "$T" "$s.infer" "$IMPG" genotype-infer -a "$PANEL" -p "$W/$s.pack" --gaf "$W/$s.gaf" --partitions "$Y/partitions.ref-first.bed" --ploidy 2 --stitch beam --switch-penalty 20 \
    --emit-mosaic "$W/$s.mosaic.tsv" --sequence-files "$PFA" -t "$THREADS" -O "$W/$s.calls.tsv" > "$W/$s.infer.log" 2>&1
  log "$s: $(grep -vc '^#' "$W/$s.calls.tsv") calls, $(grep -vc '^#' "$W/$s.mosaic.tsv") mosaic rows"
done
spec=""
for s in "${samples[@]}"; do t="AIS#1,AIS#2"; [ "${s:4:5}" = S288C ] && t="S288C#0,S288C#0"; spec+="$s=$W/$s.mosaic.tsv=$t "; done
timed "$T" score python3 -I "$SCORE" "$IMPG" "$Y/eval/aln/alignments.paf" "$Y/eval/eval.impg" "$Y/eval.fa" "$Y/panel.haplotypes.txt" "$W/score" "$spec" > "$W/score.log" 2>&1
cat "$W/score/summary.tsv" >&2
log "end positive control"
