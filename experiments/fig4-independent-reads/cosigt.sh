#!/usr/bin/env bash
# COSIGT 4b345e6 next to impg (run.sh, impg partition and impg genotype with -d $MERGE_D) on the same regions, for the 12 samples of run.sh.
# Regions: the S288C#0 windows that impg typed for sim.30, chrMT left out (rule of ../genotype-cosigt/00-regions.sh).
# 1. bwa-mem2 BAMs of the three CIH samples on the COSIGT reference, as ../genotype-cosigt/03-cosigt-inputs.sh, which made the other 9
# 2. one COSIGT run for all samples with ../genotype-cosigt/04-cosigt-run.sh, in a clone of ours
# 3. COSIGT calls -> mosaics, impg mosaics cut to the regions, a region without a call = NO_CALL row, both scored as in run.sh
# 4. who is right per region and sample, and why impg is wrong where only COSIGT is right (who_is_right.py)
# lambda01, cores 64-127 and 192-255, 32 threads. Usage: cosigt.sh   (after run.sh)
set -euxo pipefail
S=$(cd "$(dirname "$0")" && pwd); source "$S/../yeast235/config.sh"
CPUS=64-127,192-255; RUNCPU="taskset -c $CPUS nice -n 10"
GC=$ROOT/ci-tmp/genotype-check; G=$ROOT/analysis/yeast12nd/genotype; O=$ROOT/analysis/yeast12/fig4-indep; W=$ROOT/ci-tmp/fig4-d25k; C=$W/cosigt; T=$C/steps.tsv
IMPG=$ROOT/ci-tmp/d25k/impg-71b79f3/target/release/impg; IMPG0=$ROOT/impg-d98a430/target/release/impg; PANEL=$ROOT/analysis/yeast12/genotype-22ea631/syng/yeast12-cer.syng
BED=$C/regions.bed; K=$C/clone; REF=$GC/cosigt-inputs/ref.fa; TY=/moosefs/guarracino/tmp/impg-paper/ty48/out/repeats.bed   # copies of the SGD repeats, ../sub48/ty/01-run.sh
export PATH=$TOOLS:$PATH
mkdir -p "$C/inputs" "$C/bam" "$C/mosaic/cosigt" "$C/mosaic/impg"
grep -v '^#' "$W/$MERGE_D/sim.30.mosaic.tsv" | awk -F'\t' -v OFS='\t' '$3 ~ /^S288C#0#/ && $3 != "S288C#0#chrMT" {c = $3; sub(/^S288C#0#/, "", c); l = $2; gsub(/#/, "_", l); print c, $4, $5, "p" l}' | sort -u | sort -k1,1V -k2,2n > "$BED"
log "start cosigt: reference $REF, regions $BED ($(awk '{n++; bp += $3 - $2; s += $3 - $2 < 1000} END {print n " regions, " bp " bp, " s " under 1 kb"}' "$BED")), out $C, CPUs $CPUS"
# 1. BAMs
[ -e "$C/inputs/ref.fa" ] || ln -s "$REF" "$REF.fai" "$C/inputs/"   # a new link makes Snakemake redo every step
cp "$GC/cosigt-inputs/assemblies.tsv" "$GC/cosigt-inputs/samples.tsv" "$C/inputs/"
for x in sra.CIH=ERR1309301=0 sra.CIH.sub=ERR1309301=6462037 ctl.CIH-ScRAP=ERR8603902=0; do
  IFS== read -r s r n <<< "$x"; b=$O/cosigt/bam/$s.bam; [ "$n" = 0 ] || b=$C/bam/$s.bam   # n = pairs, 0 = all
  pairs() { zcat "$ROOT/reads/${r}_$1.fastq.gz" | awk -v m=$((4 * n)) '!m || NR <= m'; }
  if [ ! -s "$b.bai" ]; then
    $RUNCPU bwa-mem2 mem -t 24 -R "@RG\tID:$s\tSM:$s" "$REF" <(pairs 1) <(pairs 2) 2> "${b%.bam}.bwa-mem2.log" | $RUNCPU samtools sort -@ 6 -o "$b" -
    samtools index "$b"
  fi
  log "$s: $(samtools view -@ 8 -c -F 0x900 "$b") primary records, $(samtools view -@ 8 -c -f 4 "$b") unmapped"
  printf '%s\t%s\n' "$s" "$b" >> "$C/inputs/samples.tsv"
done
# 2. COSIGT, with four changes for speed, none changes a call. Snakemake times each step with scans of all processes of the host (3,356 processes, 0.2 s
# alone, 11 s when 32 steps scan at once): no benchmark lines. Its scheduler weighs all ready steps after each step (0.7 s of one core): 200 at a time.
# kfilt uses 1.6 to 1.8 cores: 2 threads instead of 8 (same reads). pggb -v: no drawings (120 of 164 s per region).
if [ ! -d "$K" ]; then
  git clone -q "$GC/cosigt" "$K"; git -C "$K" checkout -q 4b345e6
  mkdir -p "$K/cosigt_smk/.snakemake"; cp -al "$GC/cosigt/cosigt_smk/.snakemake/singularity" "$K/cosigt_smk/.snakemake/singularity"; cp "$GC/cosigt/.cosigt.mk" "$K/"
  sed -i '/^\s*benchmark:\s*$/,+1d' "$K"/cosigt_smk/workflow/rules/*.smk
  sed -i -e '/^kfilt:/,/^[a-z]/ s/^  threads: 8/  threads: 2/' -e 's/^  params: "-c 2 -k 101"/  params: "-c 2 -k 101 -v"/' "$K/cosigt_smk/config/config.yaml.example"
  echo "scheduler-subsample: 200" >> "$K/cosigt_smk/profiles/local/config.yaml"
fi
sed -e "s|^R=.*|R=$C/run|" -e '/cosigt_smk\/benchmarks/d' "$S/../genotype-cosigt/04-cosigt-run.sh" > "$C/04-cosigt-run.sh"   # same script, output here, a second call resumes
COSIGT_DIR=$K COSIGT_INPUTS=$C/inputs $RUNCPU bash "$C/04-cosigt-run.sh" d25k "$BED" > "$C/run.log" 2>&1
grep -E "Elapsed|Maximum resident" "$C"/run/time.*.txt >&2
# 3. mosaics on the regions and both scores. Samples and true haplotypes from the score of run.sh
S1=$W/$MERGE_D/score/summary.tsv; SAMPLES=$(tail -n +2 "$S1" | cut -f1)
for s in $SAMPLES; do
  python3 -I "$S/../genotype-cosigt/cosigt_to_mosaic.py" "$C/run/results" "$s" "$BED" "S288C#0#" > "$C/mosaic/cosigt/$s.mosaic.tsv" 2> "$C/mosaic/cosigt/$s.convert.log"
  awk -F'\t' -v OFS='\t' 'NR == FNR {k[$3 FS $4 FS $5]; next} !(("S288C#0#" $1 FS $2 FS $3) in k) {print 0, $4, "S288C#0#" $1, $2, $3, "NO_CALL:no COSIGT call"}' "$C/mosaic/cosigt/$s.mosaic.tsv" "$BED" > "$C/mosaic/cosigt/$s.calls.tsv"
  for t in mosaic calls; do awk -F'\t' 'NR == FNR {k["S288C#0#" $1 FS $2 FS $3]; next} !/^#/ && ($3 FS $4 FS $5) in k' "$BED" "$W/$MERGE_D/$s.$t.tsv" > "$C/mosaic/impg/$s.$t.tsv"; done
  log "$s: $(tail -1 "$C/mosaic/cosigt/$s.convert.log" | sed 's/.*: //') with COSIGT, impg $(cut -f3-5 "$C/mosaic/impg/$s.mosaic.tsv" | sort -u | wc -l) called, $(grep -c NO_CALL "$C/mosaic/impg/$s.calls.tsv") NO_CALL"
done
lost=$(comm -23 <(awk -F'\t' '{sub(/.*#/, "", $3); print $3 "_" $4 "_" $5}' "$C"/mosaic/cosigt/*.calls.tsv | sort -u) \
  <(grep -h -A12 "Error in rule" "$(ls -t "$C"/run/run.*.log | head -1)" | grep -oE "chr[IVXLM]+_[0-9]+_[0-9]+" | sort -u) | wc -l)
[ "$lost" = 0 ] || { log "$lost regions have no COSIGT call and no failed step in the last log: the run is not complete"; exit 1; }
sed 's/:\.5f}/!r}/g' "$HERE/genotype_score.py" > "$C/genotype_score.py"   # same program, identities in full and not with 5 decimals, for who_is_right.py
for t in cosigt impg; do
  $RUNCPU python3 -I "$C/genotype_score.py" "$IMPG0" "$G/eval/aln/alignments.paf" "$G/eval/eval.impg" "$G/eval.fa" "$G/panel.haplotypes.txt" "$C/score-$t" \
    "$(awk -F'\t' -v d="$C/mosaic/$t" 'NR > 1 {printf "%s=%s/%s.mosaic.tsv=%s ", $1, d, $1, $2}' "$S1")" > "$C/score-$t.log" 2>&1
  log "$t: $(cut -f1,14 "$C/score-$t/summary.tsv" | tail -n +2 | tr '\t\n' ' ,')"
done
# 4. causes: every pair that impg scores, the same for even reads without errors (150 bp every 10 bp of the true haplotypes), every candidate without filters
mkdir -p "$C/pairs" "$C/even"
even() {
  python3 -I - "$G/eval.fa" "$1#" > "$C/even/$1.fa" <<'PY'
import sys
seqs, name = {}, None
for l in open(sys.argv[1]):
    if l[0] == '>': name = l[1:].split()[0]; seqs[name] = []
    else: seqs[name].append(l.strip())
for name, s in ((k, ''.join(v)) for k, v in seqs.items() if k.startswith(sys.argv[2])):
    for i in range(0, len(s) - 149, 10): print(f'>{name}:{i}\n{s[i:i + 150]}')
PY
  for o in pack gaf; do $RUNCPU "$IMPG" map -a "$PANEL" -q "$C/even/$1.fa" -o $o -O "$C/even/$1.$o" -t "$THREADS" > "$C/even/$1.$o.log" 2>&1; done; }
pairs() { # NAME PACK_PREFIX options
  local n=$1 p=$2; shift 2
  $RUNCPU "$IMPG" genotype -a "$PANEL" -p "$p.pack" --gaf "$p.gaf" --partitions "$W/regions/partitions.ref-first.bed" -d $MERGE_D --top-n 1000000 -t "$THREADS" -O "$C/pairs/$n.calls.tsv" "$@" > "$C/pairs/$n.log" 2>&1; }
for s in $SAMPLES; do pairs "$s" "$W/map/$s" --ploidy 2; done
for k in $(tail -n +2 "$S1" | cut -f2 | cut -d"#" -f1 | sort -u); do   # strains of the true haplotypes
  even $k; pairs even.$k "$C/even/$k" --ploidy 2; pairs candidates.$k "$C/even/$k" --ploidy 1 --min-span-fraction 0 --min-anchors 1 --min-anchor-ratio 0
done
$RUNCPU python3 -I "$S/who_is_right.py" "$IMPG0" "$G" "$C" <(grep -P "^S288C#0#\S+\t\d+\t\d+\t(Ty|LTR)\t" "$TY") "$C/regions.tsv"
$RUNCPU python3 -I "$S/why_cosigt.py" "$IMPG0" "$G" "$C" "$C/why_cosigt.tsv"   # why COSIGT is wrong, and the part of the region that each call covers
log "end cosigt"
