#!/usr/bin/env bash
# Step 8, Fig. 4: genotyping on the SYNG panel of the S. cerevisiae haplotypes. Usage: 08-genotype.sh SUB
# Samples: (a) reads simulated from both haplotypes of HELDOUT (a ScRAP strain left out of the panel) at SIM_DEPTHS,
# wgsim 2x150 bp, insert 400 +- 50 bp, base error 0.001, no mutations, fixed seeds; (b) the public Illumina reads of
# SRA_STRAIN (ENA SRA_RUN), a panel strain. Pipeline per sample: impg map -o pack and -o gaf, then impg genotype-infer
# on the panel partitions (impg partition of the SYNG panel from the REF_HAP contigs, -w 100 kb -d $MERGE_D, rows reordered so
# that each partition is typed on its longest REF_HAP row), ploidy 2, beam stitching (settings of the genotype-infer
# benchmark, notes 2026-12-07). Scoring (genotype_score.py): a call is correct when each called haplotype is, within
# 0.001 identity, the panel haplotype closest to one true haplotype (identity from a FastGA alignment of the panel and the
# true haplotypes), at the homologous position, and the two phases match the two true haplotypes.
set -euxo pipefail
source "$(dirname "$0")/config.sh"
SUB=$1
A=$ROOT/analysis/$SUB
GT=$A/genotype
T=$A/steps.tsv
SRC=$ROOT/input/scrap135-outgroups.fa
CFA=$ROOT/input/$SUB-cer.fa
RD=$ROOT/reads
mkdir -p "$GT" "$RD"
log "start 08-genotype: subset $SUB, held-out $HELDOUT, simulated depths $SIM_DEPTHS, SRA $SRA_STRAIN $SRA_RUN, impg $IMPG"

# 1. panel = S. cerevisiae haplotypes of SUB without HELDOUT
if grep -q "^$HELDOUT#" "$CFA.fai"; then
  grep -v "^$HELDOUT#" "$CFA.fai" | cut -f1 > "$GT/panel.contigs.txt"
  samtools faidx "$CFA" -r "$GT/panel.contigs.txt" > "$GT/panel.fa"; samtools faidx "$GT/panel.fa"
  PFA=$GT/panel.fa; PANEL=$GT/panel.syng
  timed "$T" genotype.panel.syng "$IMPG" syng -f "$PFA" -o "$PANEL" -t "$THREADS" > "$GT/panel.syng.log" 2>&1
else
  PFA=$CFA; PANEL=$ROOT/syng/$SUB-cer/$SUB-cer.syng
fi
[ -s "$PANEL.1gbwt" ] || { log "missing SYNG panel $PANEL"; exit 1; }
grep -q "^$SRA_STRAIN#" "$PFA.fai" || { log "SRA strain $SRA_STRAIN is not in the panel $PFA"; exit 1; }
cut -f1 "$PFA.fai" | cut -d'#' -f1,2 | uniq > "$GT/panel.haplotypes.txt"
log "panel $PANEL from $PFA: $(paste -sd, "$GT/panel.haplotypes.txt"), $(awk '{s += $2} END {print s}' "$PFA.fai") bp"

# 2. reads
grep "^$HELDOUT#" "$SRC.fai" | cut -f1 > "$GT/heldout.contigs.txt"
[ "$(cut -d'#' -f1,2 "$GT/heldout.contigs.txt" | sort -u | paste -sd,)" = "$HELDOUT#1,$HELDOUT#2" ] || { log "$HELDOUT needs haplotypes 1 and 2 in $SRC"; exit 1; }
samtools faidx "$SRC" -r "$GT/heldout.contigs.txt" > "$GT/heldout.fa"; samtools faidx "$GT/heldout.fa"
for h in 1 2; do grep "^$HELDOUT#$h#" "$GT/heldout.fa.fai" | cut -f1 | samtools faidx "$GT/heldout.fa" -r /dev/stdin > "$GT/heldout.$h.fa"; done
samples=()
for d in $SIM_DEPTHS; do
  s=sim.$d; samples+=("$s")
  for h in 1 2; do
    samtools faidx "$GT/heldout.$h.fa"; L=$(awk '{s += $2} END {print s}' "$GT/heldout.$h.fa.fai")
    N=$((d * L / 600))   # pairs of 2x150 bp for depth d/2 on this haplotype
    "$TOOLS/wgsim" -S "$d$h" -e 0.001 -r 0 -R 0 -X 0 -h -N "$N" -1 150 -2 150 -d 400 -s 50 "$GT/heldout.$h.fa" "$GT/$s.h$h.1.fq" "$GT/$s.h$h.2.fq" > /dev/null 2> "$GT/$s.h$h.wgsim.log"
    log "$s haplotype $h: $L bp, $N read pairs"
  done
  cat "$GT/$s".h[12].[12].fq > "$GT/$s.fq"; rm "$GT/$s".h[12].[12].fq
done
for i in 1 2; do
  f=$RD/${SRA_RUN}_$i.fastq.gz; want=$(echo $SRA_MD5 | cut -d' ' -f$i)
  [ -s "$f" ] && [ "$(md5sum "$f" | cut -d' ' -f1)" = "$want" ] || curl -fsS --retry 5 -o "$f" "ftp://ftp.sra.ebi.ac.uk/vol1/fastq/${SRA_RUN:0:6}/00${SRA_RUN: -1}/$SRA_RUN/${SRA_RUN}_$i.fastq.gz"
  [ "$(md5sum "$f" | cut -d' ' -f1)" = "$want" ] || { log "$f: md5 differs from ENA $want"; exit 1; }
done
s=sra.$SRA_STRAIN; samples+=("$s")
cat "$RD/${SRA_RUN}"_[12].fastq.gz > "$GT/$s.fq.gz"
for s in "${samples[@]}"; do
  f=$GT/$s.fq; [ -s "$f" ] || f=$GT/$s.fq.gz
  ([ "${f##*.}" = gz ] && zcat "$f" || cat "$f") | awk 'NR % 4 == 2 {n++; bp += length($0)} END {print n "\t" bp}' > "$GT/$s.readstats.tsv"
  log "$s: $(cut -f1 "$GT/$s.readstats.tsv") reads, $(cut -f2 "$GT/$s.readstats.tsv") bp"
done

# 3. panel partitions, typed on REF_HAP
grep "^$REF_HAP#" "$PFA.fai" | cut -f1 > "$GT/start.txt"
timed "$T" genotype.partition "$IMPG" partition -a "$PANEL" --sequence-files "$PFA" --starting-sequences-file "$GT/start.txt" -w 100000 -d $MERGE_D -o bed --output-folder "$GT" -t "$THREADS" > "$GT/partition.log" 2>&1
python3 -I - "$GT/partitions.bed" "$REF_HAP#" > "$GT/partitions.ref-first.bed" <<'EOF'
import sys, collections
rows, order = collections.defaultdict(list), []
for l in open(sys.argv[1]):
    f = l.rstrip('\n').split('\t')
    if f[3] not in rows: order.append(f[3])
    rows[f[3]].append(f)
n = 0
for p in order:
    r = rows[p]; s = [x for x in r if x[0].startswith(sys.argv[2])]
    if s:
        n += 1; first = max(s, key=lambda x: int(x[2]) - int(x[1])); r = [first] + [x for x in r if x is not first]
    for x in r: print('\t'.join(x))
print(f'{len(order)} partitions, {n} typed on {sys.argv[2]}', file=sys.stderr)
EOF

# 4. map and genotype every sample
for s in "${samples[@]}"; do
  f=$GT/$s.fq; [ -s "$f" ] || f=$GT/$s.fq.gz
  timed "$T" "genotype.$s.map.pack" "$IMPG" map -a "$PANEL" -q "$f" -o pack -O "$GT/$s.pack" -t "$THREADS" > "$GT/$s.map.pack.log" 2>&1
  timed "$T" "genotype.$s.map.gaf" "$IMPG" map -a "$PANEL" -q "$f" -o gaf -O "$GT/$s.gaf" -t "$THREADS" > "$GT/$s.map.gaf.log" 2>&1
  timed "$T" "genotype.$s.infer" "$IMPG" genotype-infer -a "$PANEL" -p "$GT/$s.pack" --gaf "$GT/$s.gaf" --partitions "$GT/partitions.ref-first.bed" --ploidy 2 --stitch beam --switch-penalty 20 \
    --emit-mosaic "$GT/$s.mosaic.tsv" --sequence-files "$PFA" -t "$THREADS" -O "$GT/$s.calls.tsv" > "$GT/$s.infer.log" 2>&1
  log "$s: $(grep -vc '^#' "$GT/$s.calls.tsv") calls, $(grep -vc '^#' "$GT/$s.mosaic.tsv") mosaic rows"
done

# 5. truth: FastGA alignment of the panel and the held-out haplotypes, then the score
cat "$PFA" "$GT/heldout.fa" > "$GT/eval.fa"; samtools faidx "$GT/eval.fa"
rm -rf "$GT/eval"; mkdir -p "$GT/eval"
timed "$T" genotype.eval.align "$IMPG" align --sequence-files "$GT/eval.fa" --format paf --aligner fastga --sparsify none -o "$GT/eval/aln" --temp-dir "$ROOT/tmp" -t "$THREADS" > "$GT/eval/align.log" 2>&1
timed "$T" genotype.eval.index "$IMPG" index -a "$GT/eval/aln/alignments.paf" -i "$GT/eval/eval.impg" -t "$THREADS" > "$GT/eval/index.log" 2>&1
timed "$T" genotype.score python3 -I "$HERE/genotype_score.py" "$IMPG" "$GT/eval/aln/alignments.paf" "$GT/eval/eval.impg" "$GT/eval.fa" \
  "$GT/panel.haplotypes.txt" "$GT/score" "$(for s in "${samples[@]}"; do t="$HELDOUT#1,$HELDOUT#2"; [ "${s%%.*}" = sra ] && t="$SRA_STRAIN#1,$SRA_STRAIN#2"; printf '%s=%s=%s ' "$s" "$GT/$s.mosaic.tsv" "$t"; done)" > "$GT/score.log" 2>&1
cat "$GT/score/summary.tsv" >&2
log "end 08-genotype"
