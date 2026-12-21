#!/usr/bin/env bash
# COSIGT next to impg on the independent CIH reads, as experiments/genotype-cosigt (COSIGT 4b345e6, its 04-cosigt-run.sh,
# same reference, assemblies and 284 regions all.bed, whose sra.AIS calls are in cosigt-runs/all).
# 1. bwa-mem2 of sra.CIH (ERR1309301) and ctl.CIH-ScRAP (ERR8603902) on the COSIGT reference, as 03-cosigt-inputs.sh
# 2. COSIGT run cosigt-runs/cih (taskset cores 64-127)
# 3. COSIGT calls -> mosaics (cosigt_to_mosaic.py) with a calls file of NO_CALL rows; impg 9d150ec mosaics (run.sh) cut to
#    the same regions by coordinates; both scored with genotype_score.py against the Fig. 4 truth (yeast12nd eval).
# Usage: cosigt.sh   (lambda01, after run.sh wrote done)
set -euxo pipefail
source /mnt/nvme3n1/guarracino/impg-paper/yeast235/scripts/config.sh
CORES=64-127
GC=$ROOT/ci-tmp/genotype-check; G=$ROOT/analysis/yeast12nd/genotype; O=$ROOT/analysis/yeast12/fig4-indep; C=$O/cosigt
IMPG0=$ROOT/impg-d98a430/target/release/impg; BED=$GC/scripts/all.bed; T=$C/steps.tsv
export PATH=$TOOLS:$PATH
[ "$(cat "$O/done")" = 0 ] || { log "run.sh has not finished"; exit 1; }
mkdir -p "$C/inputs" "$C/bam"
log "start cosigt: reference $GC/cosigt-inputs/ref.fa, regions $BED ($(wc -l < "$BED")), out $C, cores $CORES"
declare -A RUN=([sra.CIH]=ERR1309301 [ctl.CIH-ScRAP]=ERR8603902)
ln -sf "$GC/cosigt-inputs/ref.fa" "$GC/cosigt-inputs/ref.fa.fai" "$C/inputs/"; cp "$GC/cosigt-inputs/assemblies.tsv" "$C/inputs/"
printf 'sample\talignment\n' > "$C/inputs/samples.tsv"
for s in sra.CIH ctl.CIH-ScRAP; do
  r=${RUN[$s]}
  [ -s "$C/bam/$s.bam.bai" ] || timed "$T" "$s.bwa-mem2" taskset -c $CORES bash -c "bwa-mem2 mem -t $THREADS -R '@RG\tID:$s\tSM:$s' $GC/cosigt-inputs/ref.fa $ROOT/reads/${r}_1.fastq.gz $ROOT/reads/${r}_2.fastq.gz 2> $C/bam/$s.bwa-mem2.log | samtools sort -@ 8 -o $C/bam/$s.bam - && samtools index $C/bam/$s.bam"
  log "$s: $(samtools view -c -F 0x900 "$C/bam/$s.bam") primary records, $(samtools view -c -f 4 "$C/bam/$s.bam") unmapped"
  printf '%s\t%s\n' "$s" "$C/bam/$s.bam" >> "$C/inputs/samples.tsv"
done
[ -d "$GC/cosigt-runs/cih/benchmarks.1" ] || COSIGT_INPUTS=$C/inputs taskset -c $CORES bash "$GC/scripts/04-cosigt-run.sh" cih "$BED" > "$C/cosigt-run.log" 2>&1
grep -E "Elapsed|Maximum resident" "$GC"/cosigt-runs/cih/time.*.txt >&2
# 3. mosaics on the 284 regions and score
mkdir -p "$C/mosaic/cosigt" "$C/mosaic/impg"
nocall() { python3 -I -c '
import sys
called = {(l.split("\t")[2], l.split("\t")[3], l.split("\t")[4]) for l in open(sys.argv[1]) if not l.startswith("#")}
for l in open(sys.argv[2]):
    c, s, e, lab = l.rstrip("\n").split("\t")[:4]
    if ("S288C#0#" + c, s, e) not in called: print(f"0\t{lab}\tS288C#0#{c}\t{s}\t{e}\tNO_CALL:no call on this region")' "$1" "$BED"; }
for s in sra.AIS sra.CIH ctl.CIH-ScRAP; do
  res=$GC/cosigt-runs/cih/results; [ $s = sra.AIS ] && res=$GC/cosigt-runs/all/results
  python3 -I "$GC/scripts/cosigt_to_mosaic.py" "$res" "$s" "$BED" "S288C#0#" > "$C/mosaic/cosigt/$s.mosaic.tsv" 2> "$C/mosaic/cosigt/$s.convert.log"
  nocall "$C/mosaic/cosigt/$s.mosaic.tsv" > "$C/mosaic/cosigt/$s.calls.tsv"
  # impg rows whose window is an all.bed region; regions without such rows become NO_CALL rows
  awk -F'\t' 'NR == FNR {k["S288C#0#" $1 FS $2 FS $3]; next} !/^#/ && ($3 FS $4 FS $5) in k' "$BED" "$O/$s.mosaic.tsv" > "$C/mosaic/impg/$s.mosaic.tsv"
  { awk -F'\t' 'NR == FNR {k["S288C#0#" $1 FS $2 FS $3]; next} !/^#/ && ($3 FS $4 FS $5) in k && $NF ~ /^NO_CALL/' "$BED" "$O/$s.calls.tsv"; nocall "$C/mosaic/impg/$s.mosaic.tsv" | awk -F'\t' 'NR == FNR {k[$3 FS $4 FS $5]; next} !(($3 FS $4 FS $5) in k)' <(grep -v '^#' "$O/$s.calls.tsv") -; } > "$C/mosaic/impg/$s.calls.tsv"
  log "$s: COSIGT $(tail -1 "$C/mosaic/cosigt/$s.convert.log" | sed 's/.*: //'); impg windows on all.bed regions $(cut -f3-5 "$C/mosaic/impg/$s.mosaic.tsv" | sort -u | wc -l), impg NO_CALL on them $(awk '/NO_CALL:/ {n++} END {print n + 0}' "$C/mosaic/impg/$s.calls.tsv") (of which not an impg window $(awk '/no call on this region/ {n++} END {print n + 0}' "$C/mosaic/impg/$s.calls.tsv"))"
done
for t in cosigt impg; do
  timed "$T" "score.$t" taskset -c $CORES python3 -I "$HERE/genotype_score.py" "$IMPG0" "$G/eval/aln/alignments.paf" "$G/eval/eval.impg" "$G/eval.fa" "$G/panel.haplotypes.txt" "$C/score-$t" \
    "sra.AIS=$C/mosaic/$t/sra.AIS.mosaic.tsv=AIS#1,AIS#2 sra.CIH=$C/mosaic/$t/sra.CIH.mosaic.tsv=CIH#1,CIH#2 ctl.CIH-ScRAP=$C/mosaic/$t/ctl.CIH-ScRAP.mosaic.tsv=CIH#1,CIH#2" > "$C/score-$t.log" 2>&1
  log "$t: $(cut -f1,14 "$C/score-$t/summary.tsv" | tail -n +2 | tr '\n' ' ')"
done
echo 0 > "$C/done"
log "end cosigt"
