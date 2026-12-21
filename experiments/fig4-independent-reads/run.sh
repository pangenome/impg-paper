#!/usr/bin/env bash
# Fig. 4b with Illumina reads independent of the assembly: strain CIH (PB12), panel haplotypes CIH#1 and CIH#2.
# Reads: 1,011 Genomes run ERR1309301 (PRJEB13017, Peter 2018), not used by ScRAP to build, phase or polish CIH.
# Control: ScRAP's own CIH run ERR8603902 (PRJEB50706), the reads ScRAP used for Pilon, phasing and Hapo-G (circular, as AIS).
# Same panel, partitions and genotype-infer command as fig4-nodeweight r464 (impg 9d150ec defaults); sra.AIS remapped with
# 9d150ec to check that the 22ea631 packs and GAFs of r464 are reproduced. Scored against the draft truth as fallback.sh.
# lambda01, cores 64-127, 32 threads. Usage: run.sh
set -euxo pipefail
source /mnt/nvme3n1/guarracino/impg-paper/yeast235/scripts/config.sh
CORES=64-127
IMPG=$ROOT/impg-9d150ec/target/release/impg; IMPG0=$ROOT/impg-d98a430/target/release/impg
W=$ROOT/analysis/yeast12/genotype-22ea631; R464=$W/r464; G=$ROOT/analysis/yeast12nd/genotype
PFA=$ROOT/input/yeast12-cer.fa; PANEL=$W/syng/yeast12-cer.syng; PART=$W/partitions.ref-first.bed
O=$ROOT/analysis/yeast12/fig4-indep; T=$O/steps.tsv; RD=$ROOT/reads
mkdir -p "$O"
log "start fig4-independent-reads: impg $IMPG ($("$IMPG" --version), commit $(git -C "$ROOT/impg-9d150ec" rev-parse HEAD), md5 $(md5sum < "$IMPG" | cut -c1-8)), panel $PANEL, partitions $PART, out $O, cores $CORES, threads $THREADS"
# 1. reads from ENA, md5 checked
declare -A RUN=([sra.CIH]=ERR1309301 [ctl.CIH-ScRAP]=ERR8603902)
declare -A MD5=([ERR1309301]="9254541e14092eccfd4ceb8624c5f121 80017132c61bd1fcfde4b61bb01619b1" [ERR8603902]="44badf4cc8996fc36138add78db2823a a7f32d205a20390a9f6774603b9011ae")
for s in sra.CIH ctl.CIH-ScRAP; do
  r=${RUN[$s]}
  for i in 1 2; do
    f=$RD/${r}_$i.fastq.gz; want=$(echo ${MD5[$r]} | cut -d' ' -f$i)
    [ -s "$f" ] && [ "$(md5sum "$f" | cut -d' ' -f1)" = "$want" ] || curl -fsS --retry 5 -o "$f" "ftp://ftp.sra.ebi.ac.uk/vol1/fastq/${r:0:6}/00${r: -1}/$r/${r}_$i.fastq.gz"
    [ "$(md5sum "$f" | cut -d' ' -f1)" = "$want" ] || { log "$f: md5 differs from ENA $want"; exit 1; }
  done
  cat "$RD/${r}"_[12].fastq.gz > "$O/$s.fq.gz"
  zcat "$O/$s.fq.gz" | awk 'NR % 4 == 2 {n++; bp += length($0); l[length($0)]++} END {print n "\t" bp; for (k in l) print "len\t" k "\t" l[k] > "/dev/stderr"}' > "$O/$s.readstats.tsv" 2> "$O/$s.readlen.tsv"
  log "$s ($r): $(cut -f1 "$O/$s.readstats.tsv") reads, $(cut -f2 "$O/$s.readstats.tsv") bp, read lengths (top 3): $(sort -k3,3nr "$O/$s.readlen.tsv" | head -3 | cut -f2,3 | tr '\t\n' ': ')"
done
ln -sf "$ROOT/analysis/yeast12/genotype/sra.AIS.fq.gz" "$O/sra.AIS.fq.gz"; cp "$W/sra.AIS.readstats.tsv" "$O/"
# 2. map and genotype-infer, as run.sh step 3 and fallback.sh
for s in sra.AIS sra.CIH ctl.CIH-ScRAP; do
  timed "$T" "$s.map.pack" taskset -c $CORES "$IMPG" map -a "$PANEL" -q "$O/$s.fq.gz" -o pack -O "$O/$s.pack" -t "$THREADS" > "$O/$s.map.pack.log" 2>&1
  timed "$T" "$s.map.gaf" taskset -c $CORES "$IMPG" map -a "$PANEL" -q "$O/$s.fq.gz" -o gaf -O "$O/$s.gaf" -t "$THREADS" > "$O/$s.map.gaf.log" 2>&1
  timed "$T" "$s.infer" taskset -c $CORES "$IMPG" genotype-infer -a "$PANEL" -p "$O/$s.pack" --gaf "$O/$s.gaf" --partitions "$PART" --ploidy 2 --stitch beam --switch-penalty 20 \
    --emit-mosaic "$O/$s.mosaic.tsv" --sequence-files "$PFA" -t "$THREADS" -O "$O/$s.calls.tsv" > "$O/$s.infer.log" 2>&1
  log "$s: $(grep -vc '^#' "$O/$s.calls.tsv") calls, NO_CALL $(grep -c NO_CALL "$O/$s.calls.tsv"), fallback warnings $(awk '/ranking with the unweighted cosine/ {n++} END {print n + 0}' "$O/$s.infer.log")"
done
# check: 9d150ec map of AIS = 22ea631 map of r464 (sorted, map row order is not deterministic), and the same calls as r464
for x in pack gaf; do log "sra.AIS $x sorted md5: 9d150ec $(sort "$O/sra.AIS.$x" | md5sum | cut -c1-8), 22ea631 $(sort "$W/sra.AIS.$x" | md5sum | cut -c1-8)"; done
log "sra.AIS calls rows not in r464: $(awk '/^#/ {next} NR == FNR {a[$0]; next} !($0 in a) {n++} END {print n + 0}' "$R464/sra.AIS.calls.tsv" "$O/sra.AIS.calls.tsv")"
# 3. score: r464 simulated mosaics + the three read sets, truth of the draft (yeast12nd eval, impg d98a430)
for s in sim.2 sim.5 sim.10 sim.30; do cp "$R464/$s.mosaic.tsv" "$R464/$s.calls.tsv" "$O/"; cp "$W/$s.readstats.tsv" "$O/"; done
spec=""; for s in sim.2 sim.5 sim.10 sim.30; do spec+="$s=$O/$s.mosaic.tsv=$HELDOUT#1,$HELDOUT#2 "; done
spec+="sra.AIS=$O/sra.AIS.mosaic.tsv=AIS#1,AIS#2 sra.CIH=$O/sra.CIH.mosaic.tsv=CIH#1,CIH#2 ctl.CIH-ScRAP=$O/ctl.CIH-ScRAP.mosaic.tsv=CIH#1,CIH#2"
timed "$T" score taskset -c $CORES python3 -I "$HERE/genotype_score.py" "$IMPG0" "$G/eval/aln/alignments.paf" "$G/eval/eval.impg" "$G/eval.fa" "$G/panel.haplotypes.txt" "$O/score" "$spec" > "$O/score.log" 2>&1
log "summary: $(cut -f1,14 "$O/score/summary.tsv" | tail -n +2 | tr '\n' ' '); r464: $(cut -f1,14 "$R464/score12nd/summary.tsv" | tail -n +2 | tr '\n' ' ')"
echo 0 > "$O/done"
log "end fig4-independent-reads"
