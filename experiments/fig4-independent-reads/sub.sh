#!/usr/bin/env bash
# Depth control: the first 6,462,037 pairs of ERR1309301 (1,305,331,474 bp at 2x101, the bp of the ScRAP CIH run ERR8603902),
# same map, genotype-infer and score as run.sh. Separates read depth from the reuse of the assembly's own reads.
# lambda01, cores 64-127, 32 threads. Usage: sub.sh (after run.sh)
set -euxo pipefail
source /mnt/nvme3n1/guarracino/impg-paper/yeast235/scripts/config.sh
CORES=64-127; N=6462037; s=sra.CIH.sub
IMPG=$ROOT/impg-9d150ec/target/release/impg; IMPG0=$ROOT/impg-d98a430/target/release/impg
W=$ROOT/analysis/yeast12/genotype-22ea631; G=$ROOT/analysis/yeast12nd/genotype; O=$ROOT/analysis/yeast12/fig4-indep; T=$O/steps.tsv
PFA=$ROOT/input/yeast12-cer.fa; PANEL=$W/syng/yeast12-cer.syng; PART=$W/partitions.ref-first.bed
log "start sub: first $N pairs of ERR1309301"
{ zcat "$ROOT/reads/ERR1309301_1.fastq.gz" | awk -v m=$((4 * N)) 'NR <= m'; zcat "$ROOT/reads/ERR1309301_2.fastq.gz" | awk -v m=$((4 * N)) 'NR <= m'; } | gzip -1 > "$O/$s.fq.gz"
zcat "$O/$s.fq.gz" | awk 'NR % 4 == 2 {n++; bp += length($0)} END {print n "\t" bp}' > "$O/$s.readstats.tsv"
log "$s: $(cut -f1 "$O/$s.readstats.tsv") reads, $(cut -f2 "$O/$s.readstats.tsv") bp (ScRAP ERR8603902: $(cut -f2 "$O/ctl.CIH-ScRAP.readstats.tsv") bp)"
timed "$T" "$s.map.pack" taskset -c $CORES "$IMPG" map -a "$PANEL" -q "$O/$s.fq.gz" -o pack -O "$O/$s.pack" -t "$THREADS" > "$O/$s.map.pack.log" 2>&1
timed "$T" "$s.map.gaf" taskset -c $CORES "$IMPG" map -a "$PANEL" -q "$O/$s.fq.gz" -o gaf -O "$O/$s.gaf" -t "$THREADS" > "$O/$s.map.gaf.log" 2>&1
timed "$T" "$s.infer" taskset -c $CORES "$IMPG" genotype-infer -a "$PANEL" -p "$O/$s.pack" --gaf "$O/$s.gaf" --partitions "$PART" --ploidy 2 --stitch beam --switch-penalty 20 \
  --emit-mosaic "$O/$s.mosaic.tsv" --sequence-files "$PFA" -t "$THREADS" -O "$O/$s.calls.tsv" > "$O/$s.infer.log" 2>&1
timed "$T" score.sub taskset -c $CORES python3 -I "$HERE/genotype_score.py" "$IMPG0" "$G/eval/aln/alignments.paf" "$G/eval/eval.impg" "$G/eval.fa" "$G/panel.haplotypes.txt" "$O/score-sub" \
  "$s=$O/$s.mosaic.tsv=CIH#1,CIH#2" > "$O/score-sub.log" 2>&1
log "sub summary: $(cut -f1,14 "$O/score-sub/summary.tsv" | tail -n +2 | tr '\n' ' ')"
echo 0 > "$O/sub.done"
log "end sub"
