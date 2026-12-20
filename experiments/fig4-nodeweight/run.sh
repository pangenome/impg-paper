#!/usr/bin/env bash
# Fig. 4a-b rerun on yeast12 with impg 22ea631 (#462, SYNG --node-weight sqrt-idf default) and with --node-weight none.
# Same inputs and commands as yeast235/08-genotype.sh (reads, eval alignment and truth reused from analysis/yeast12/genotype);
# new build: SYNG panel, partitions, impg map pack/gaf, genotype-infer once per weight, genotype_score.py per weight.
# Runs on lambda01, cores 64-127 (32 threads, as THREADS of config.sh). Usage: run.sh
set -euxo pipefail
source /mnt/nvme3n1/guarracino/impg-paper/yeast235/scripts/config.sh
CORES=64-127
IMPG=$ROOT/impg-22ea631/target/release/impg
G0=$ROOT/analysis/yeast12/genotype          # 2026-12-11 run (impg d98a430): reads, eval alignment, panel list
W=$ROOT/analysis/yeast12/genotype-22ea631
T=$W/steps.tsv
mkdir -p "$W"
log "start fig4-nodeweight: impg $IMPG ($("$IMPG" --version)), commit $(git -C "$ROOT/impg-22ea631" rev-parse HEAD), old $G0, out $W, cores $CORES, threads $THREADS"
SAMPLES="sim.2 sim.5 sim.10 sim.30 sra.AIS"
# 1. SYNG panel of yeast12-cer (HELDOUT BBF is not in yeast12), as 04-syng.sh
mkdir -p "$W/syng"
timed "$T" syng taskset -c $CORES "$IMPG" syng -f "$ROOT/input/yeast12-cer.fa" -o "$W/syng/yeast12-cer.syng" -t "$THREADS" -v 2 > "$W/syng/syng.log" 2>&1
for f in "$W"/syng/yeast12-cer.syng.*; do b=$(basename "$f"); log "syng $b: md5 new $(md5sum < "$f" | cut -c1-8), d98a430 $(md5sum < "$ROOT/syng/yeast12-cer/$b" | cut -c1-8)"; done
PANEL=$W/syng/yeast12-cer.syng; PFA=$ROOT/input/yeast12-cer.fa
# 2. partitions typed on S288C#0, as 08-genotype.sh step 3
timed "$T" genotype.partition taskset -c $CORES "$IMPG" partition -a "$PANEL" --sequence-files "$PFA" --starting-sequences-file "$G0/start.txt" -w 100000 -d 20k -o bed --output-folder "$W" -t "$THREADS" > "$W/partition.log" 2>&1
python3 -I - "$W/partitions.bed" "$REF_HAP#" > "$W/partitions.ref-first.bed" <<'EOF'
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
log "partitions: new $(md5sum < "$W/partitions.ref-first.bed" | cut -c1-8) ($(wc -l < "$W/partitions.ref-first.bed") rows), d98a430 $(md5sum < "$G0/partitions.ref-first.bed" | cut -c1-8) ($(wc -l < "$G0/partitions.ref-first.bed") rows)"
# 3. map once, infer per weight, as 08-genotype.sh step 4
for s in $SAMPLES; do
  f=$G0/$s.fq; [ -s "$f" ] || f=$G0/$s.fq.gz
  timed "$T" "genotype.$s.map.pack" taskset -c $CORES "$IMPG" map -a "$PANEL" -q "$f" -o pack -O "$W/$s.pack" -t "$THREADS" > "$W/$s.map.pack.log" 2>&1
  timed "$T" "genotype.$s.map.gaf" taskset -c $CORES "$IMPG" map -a "$PANEL" -q "$f" -o gaf -O "$W/$s.gaf" -t "$THREADS" > "$W/$s.map.gaf.log" 2>&1
  for v in none sqrt-idf; do
    mkdir -p "$W/$v"
    timed "$T" "genotype.$s.infer.$v" taskset -c $CORES "$IMPG" genotype-infer -a "$PANEL" -p "$W/$s.pack" --gaf "$W/$s.gaf" --partitions "$W/partitions.ref-first.bed" --ploidy 2 --stitch beam --switch-penalty 20 \
      --node-weight $v --emit-mosaic "$W/$v/$s.mosaic.tsv" --sequence-files "$PFA" -t "$THREADS" -O "$W/$v/$s.calls.tsv" > "$W/$v/$s.infer.log" 2>&1
    log "$s $v: $(grep -vc '^#' "$W/$v/$s.calls.tsv") calls, $(grep -c 'NO_CALL' "$W/$v/$s.calls.tsv") NO_CALL, $(grep -vc '^#' "$W/$v/$s.mosaic.tsv") mosaic rows"
  done
  cp "$G0/$s.readstats.tsv" "$W/"
done
# 4. score each weight against the 2026-12-11 truth (same eval alignment and index, read with their d98a430 build), as 08-genotype.sh step 5
IMPG0=$ROOT/impg-d98a430/target/release/impg
for v in none sqrt-idf; do
  timed "$T" "genotype.score.$v" taskset -c $CORES python3 -I "$HERE/genotype_score.py" "$IMPG0" "$G0/eval/aln/alignments.paf" "$G0/eval/eval.impg" "$G0/eval.fa" \
    "$G0/panel.haplotypes.txt" "$W/$v/score" "$(for s in $SAMPLES; do t="$HELDOUT#1,$HELDOUT#2"; [ "${s%%.*}" = sra ] && t="$SRA_STRAIN#1,$SRA_STRAIN#2"; printf '%s=%s=%s ' "$s" "$W/$v/$s.mosaic.tsv" "$t"; done)" > "$W/$v/score.log" 2>&1
  log "$v summary:"; cat "$W/$v/score/summary.tsv" >&2
done
echo 0 > "$W/done"
log "end fig4-nodeweight"
