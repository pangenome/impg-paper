#!/usr/bin/env bash
# One syncmer length K (smer 8): yeast12-cer SYNG index (7 S. cerevisiae haplotypes), then for the 9 samples of
# genotype-cosigt/07-impg-variants.sh impg map -o pack and -o gaf and genotype-infer with the same options and the same
# k=63 partitions (experiments/yeast235/08-genotype.sh), score A (genotype_score.py), and per-window impg genotype cos
# reports on pos.AIS.30 (masked nodes per window; candidates with no span minimum for the example window).
# Usage: 01-run.sh K IMPG_BINARY   (lambda01, pinned with taskset by the caller)
set -euxo pipefail
source /mnt/nvme3n1/guarracino/impg-paper/yeast235/scripts/config.sh
K=$1; BIN=$2
SK=$ROOT/ci-tmp/syncmer-k
G=$ROOT/ci-tmp/genotype-check
W=$SK/k$K
Y=$ROOT/analysis/yeast12/genotype
PFA=$ROOT/input/yeast12-cer.fa
PANEL=$W/yeast12-cer.k$K.syng
EX=S288C#0#chrVII:441094-500182
T=$W/steps.tsv
mkdir -p "$W/cos"
log "start k=$K: impg $BIN ($("$BIN" --version)), panel $PFA, partitions $Y/partitions.ref-first.bed, threads $THREADS, cores $(taskset -cp $$)"
timed "$T" syng "$BIN" syng -f "$PFA" -o "$PANEL" --syncmer-length "$K" --smer-length 8 -t "$THREADS" -v 2 > "$W/syng.log" 2>&1
cat "$PANEL.meta" >&2
log "index bytes: $(du -cb "$PANEL".* | tail -1 | cut -f1) ($(ls "$PANEL".* | wc -l) files)"
spec=""
for s in sim.2 sim.5 sim.10 sim.30 sra.AIS pos.AIS.10 pos.AIS.30 pos.S288C.10 pos.S288C.30; do
  case $s in pos.*) f=$G/posctl/$s.fq;; sra.*) f=$Y/$s.fq.gz;; *) f=$Y/$s.fq;; esac
  [ -s "$f" ] || { log "missing reads $f"; exit 1; }
  timed "$T" "$s.map.pack" "$BIN" map -a "$PANEL" -q "$f" -o pack -O "$W/$s.pack" -t "$THREADS" > "$W/$s.map.pack.log" 2>&1
  timed "$T" "$s.map.gaf" "$BIN" map -a "$PANEL" -q "$f" -o gaf -O "$W/$s.gaf" -t "$THREADS" > "$W/$s.map.gaf.log" 2>&1
  timed "$T" "$s.infer" "$BIN" genotype-infer -a "$PANEL" -p "$W/$s.pack" --gaf "$W/$s.gaf" --partitions "$Y/partitions.ref-first.bed" --ploidy 2 --stitch beam --switch-penalty 20 \
    --emit-mosaic "$W/$s.mosaic.tsv" --sequence-files "$PFA" -t "$THREADS" -O "$W/$s.calls.tsv" > "$W/$s.infer.log" 2>&1
  log "$s: reads $f, $(grep -vc '^#' "$W/$s.calls.tsv") calls, $(grep -vc '^#' "$W/$s.mosaic.tsv") mosaic rows, $(grep -c 'NO_CALL' "$W/$s.calls.tsv") NO_CALL rows, $(wc -l < "$W/$s.gaf") GAF records"
  t="BBF#1,BBF#2"; case $s in sra.AIS|pos.AIS.*) t="AIS#1,AIS#2";; pos.S288C.*) t="S288C#0,S288C#0";; esac
  spec+="$s=$W/$s.mosaic.tsv=$t "
done
timed "$T" score python3 -I "$G/scripts/genotype_score.py" "$IMPG" "$Y/eval/aln/alignments.paf" "$Y/eval/eval.impg" "$Y/eval.fa" "$Y/panel.haplotypes.txt" "$W/score" "$spec" > "$W/score.log" 2>&1
cat "$W/score/summary.tsv" >&2
# masked nodes: impg genotype cos on the typed row of every partition (masking depends on the panel and the candidates only)
awk -F'\t' '!seen[$4]++ {print $1"\t"$2"\t"$3}' "$Y/partitions.ref-first.bed" > "$W/cos/windows.tsv"
log "genotype cos on $(wc -l < "$W/cos/windows.tsv") typed partition rows with pack $W/pos.AIS.30.pack"
xargs -P "$THREADS" -L 1 bash -c '"$0" genotype cos -a "$1" -p "$2" -r "$4:$5-$6" --ploidy 2 --top-n 1 -t 1 > "$3/$4_$5_$6.tsv" 2> "$3/$4_$5_$6.log"; rc=$?; echo "$4:$5-$6	$rc" >> "$3/exit.tsv"' "$BIN" "$PANEL" "$W/pos.AIS.30.pack" "$W/cos" < "$W/cos/windows.tsv"
log "genotype cos exit codes (code count): $(cut -f2 "$W/cos/exit.tsv" | sort | uniq -c | tr '\n' ' ')"
for r in $(awk -F'\t' '$2 != 0 {print $1}' "$W/cos/exit.tsv"); do log "genotype cos $r failed: $(tail -1 "$W/cos/$(echo "$r" | tr ':-' '__').log")"; done
log "shared_nodes_masked summed over windows: $(cat "$W"/cos/*.tsv | awk -F'\t' '$1 == "#shared_nodes_masked" {n++; s += $2} END {print s " in " n " windows"}')"
"$BIN" genotype cos -a "$PANEL" -p "$W/pos.AIS.30.pack" -r "$EX" --ploidy 2 --top-n 1 --min-span-fraction 0 --emit-report "$W/example.report.tsv" -t 1 > "$W/example.cos.tsv" 2> "$W/example.cos.log"
log "example $EX, candidates with no span minimum: $(awk -F'\t' '$1 == "#section" {sec = $2; next} sec == "candidates" && $1 != "candidate_index" {printf "%s anchors %s span %s; ", $3, $7, $8}' "$W/example.report.tsv")"
log "end k=$K"
