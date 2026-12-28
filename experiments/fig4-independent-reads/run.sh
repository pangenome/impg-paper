#!/usr/bin/env bash
# Fig. 4a and 4b: impg genotype (38c87e2, defaults) on the SYNG panel of 7 S. cerevisiae haplotypes (panel of ../fig4-nodeweight/run.sh).
# Samples: reads simulated from the left-out strain BBF (sim.*, made by ../yeast235/08-genotype.sh), public reads of CIH (PB12) that no step of
# its assembly used (sra.CIH, 1,011 Genomes run ERR1309301, PRJEB13017, Peter 2018) and their first pairs (sra.CIH.sub, sub.sh), and two
# circular controls, the reads that ScRAP used for Pilon, phasing and Hapo-G: ctl.CIH-ScRAP (ERR8603902, PRJEB50706) and sra.AIS (ERR8603840).
# Positive controls: reads simulated from two strains of the panel (pos.*, ../genotype-cosigt/01-positive-control.sh).
# Regions: impg partition with -d $MERGE_D (25k). impg genotype joins the pieces of a haplotype in a region with -d $MERGE_D too (the figure) and with its default -d 0 (the figure until 2026-12-28).
# Truth of the figure: FastGA alignment of panel and BBF (yeast12nd eval, impg e1aad21), read with impg d98a430.
# lambda01, cores 64-127 and 192-255, 32 threads. Usage: run.sh   (after fetch.sh)
set -euxo pipefail
S=$(cd "$(dirname "$0")" && pwd); source "$S/../yeast235/config.sh"
export IMPG=$ROOT/ci-tmp/main-38c87e2/impg/target/release/impg; IMPG0=$ROOT/impg-d98a430/target/release/impg
export PFA=$ROOT/input/yeast12-cer.fa PANEL=$ROOT/analysis/yeast12/genotype-22ea631/syng/yeast12-cer.syng CPUS=64-127,192-255
export Y=$ROOT/analysis/yeast12/genotype O=$ROOT/analysis/yeast12/fig4-indep W=$ROOT/ci-tmp/fig4-d25k T=$ROOT/ci-tmp/fig4-d25k/steps.tsv
export P=$ROOT/ci-tmp/genotype-check/posctl; G=$ROOT/analysis/yeast12nd/genotype; RD=$ROOT/reads
SAMPLES="sim.2 sim.5 sim.10 sim.30 sra.AIS sra.CIH sra.CIH.sub ctl.CIH-ScRAP pos.AIS.10 pos.AIS.30 pos.S288C.10 pos.S288C.30"
mkdir -p "$O" "$W/map"
log "start fig4: impg $("$IMPG" --version), commit $(git -C "${IMPG%/target/*}" rev-parse HEAD), md5 $(md5sum < "$IMPG" | cut -c1-8), panel $PANEL, truth $G/eval, samples $SAMPLES, out $W, CPUs $CPUS"
# 1. reads of CIH from the ENA files (md5 checked)
declare -A RUN=([sra.CIH]=ERR1309301 [ctl.CIH-ScRAP]=ERR8603902)
declare -A MD5=([ERR1309301]="9254541e14092eccfd4ceb8624c5f121 80017132c61bd1fcfde4b61bb01619b1" [ERR8603902]="44badf4cc8996fc36138add78db2823a a7f32d205a20390a9f6774603b9011ae")
for s in sra.CIH ctl.CIH-ScRAP; do
  [ ! -s "$O/$s.readstats.tsv" ] || { log "$s: reads exist, $(paste -sd' ' "$O/$s.readstats.tsv") (reads, bp)"; continue; }
  r=${RUN[$s]}
  for i in 1 2; do [ "$(md5sum "$RD/${r}_$i.fastq.gz" | cut -d' ' -f1)" = "$(echo ${MD5[$r]} | cut -d' ' -f$i)" ] || { log "$r $i: md5 differs from ENA"; exit 1; }; done
  cat "$RD/${r}"_[12].fastq.gz > "$O/$s.fq.gz"
  zcat "$O/$s.fq.gz" | awk 'NR % 4 == 2 {n++; bp += length($0); l[length($0)]++} END {print n "\t" bp; for (k in l) print "len\t" k "\t" l[k] > "/dev/stderr"}' > "$O/$s.readstats.tsv" 2> "$O/$s.readlen.tsv"
done
bash "$S/sub.sh"
# 2. regions: one row of S288C#0 (the longest) first in each partition, so that impg genotype types S288C#0 where it can
R=$W/regions; export R; mkdir -p "$R" "$W/0" "$W/$MERGE_D"
timed "$T" partition taskset -c $CPUS nice -n 10 "$IMPG" partition -a "$PANEL" --sequence-files "$PFA" --starting-sequences-file "$Y/start.txt" -w 100000 -d $MERGE_D -o bed --output-folder "$R" -t "$THREADS" > "$R/partition.log" 2>&1
python3 -I - "$R/partitions.bed" "$REF_HAP#" > "$R/partitions.ref-first.bed" <<'EOF'
import sys, collections
rows = collections.defaultdict(list)
for l in open(sys.argv[1]): f = l.rstrip('\n').split('\t'); rows[f[3]].append(f)
n = 0
for r in rows.values():
    s = [x for x in r if x[0].startswith(sys.argv[2])]
    if s: n += 1; first = max(s, key=lambda x: int(x[2]) - int(x[1])); r = [first] + [x for x in r if x is not first]
    for x in r: print('\t'.join(x))
print(f'{len(rows)} partitions, {n} typed on {sys.argv[2]}', file=sys.stderr)
EOF
log "regions: $(wc -l < "$R/partitions.ref-first.bed") rows"
# 3. map every sample once, 4 at a time; 4. impg genotype with both distances, 8 at a time
fq() { case $1 in sim.*) echo "$Y/$1.fq";; sra.AIS) echo "$Y/$1.fq.gz";; pos.*) echo "$P/$1.fq";; *) echo "$O/$1.fq.gz";; esac; }
map() { timed "$T" "map.$1.$2" taskset -c $CPUS nice -n 10 "$IMPG" map -a "$PANEL" -q "$(fq "$1")" -o "$2" -O "$W/map/$1.$2" -t 8 > "$W/map/$1.$2.log" 2>&1; }
genotype() {
  timed "$T" "genotype.$2.$1" taskset -c $CPUS nice -n 10 "$IMPG" genotype -a "$PANEL" -p "$W/map/$1.pack" --gaf "$W/map/$1.gaf" --partitions "$R/partitions.ref-first.bed" -d "$2" --ploidy 2 --stitch beam --switch-penalty 20 \
    --emit-mosaic "$W/$2/$1.mosaic.tsv" -t 4 -O "$W/$2/$1.calls.tsv" > "$W/$2/$1.genotype.log" 2>&1
  log "$1 -d $2: $(grep -vc '^#' "$W/$2/$1.calls.tsv") windows, NO_CALL $(awk '/NO_CALL/ {n++} END {print n + 0}' "$W/$2/$1.calls.tsv")"; }
export -f log timed fq map genotype
for s in $SAMPLES; do printf '%s\n' "$s pack" "$s gaf"; done | xargs -P 4 -L 1 bash -euc 'map "$0" "$1"'
for s in $SAMPLES; do printf '%s\n' "$s 0" "$s $MERGE_D"; done | xargs -P 8 -L 1 bash -euc 'genotype "$0" "$1"'
# 5. score
for d in 0 $MERGE_D; do
  spec=""; for s in $SAMPLES; do case $s in sim.*) t="$HELDOUT#1,$HELDOUT#2";; *AIS*) t="AIS#1,AIS#2";; *CIH*) t="CIH#1,CIH#2";; *) t="$REF_HAP,$REF_HAP";; esac; spec+="$s=$W/$d/$s.mosaic.tsv=$t "; done
  timed "$T" "score.$d" taskset -c $CPUS nice -n 10 python3 -I "$HERE/genotype_score.py" "$IMPG0" "$G/eval/aln/alignments.paf" "$G/eval/eval.impg" "$G/eval.fa" "$G/panel.haplotypes.txt" "$W/$d/score" "$spec" > "$W/$d/score.log" 2>&1
  log "-d $d: $(cut -f1,14 "$W/$d/score/summary.tsv" | tail -n +2 | tr '\t\n' ' ,')"
done
log "end fig4"
