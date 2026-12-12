#!/usr/bin/env bash
# Zero-coverage sample: sim.30 at chrXI:649919-659919 (genotype-genes, all set), 0 GAF records on the region graph.
# impg project on the empty GAF, then impg genotype cos --graph --proj, raw and length-normalized.
# Usage: 13-zero-coverage.sh IMPG OUTDIR   (lambda01)
set -euxo pipefail
source "$(dirname "$0")/config.sh"
BIN=$1; O=$2; mkdir -p "$O"; R=chrXI_649919_659919; SRC=$GG/graph/all/$R
cp "$SRC/g.gfa" "$SRC/sim.30.gaf" "$O/"
log "start zero coverage with $("$BIN" --version) on $R sim.30: $(wc -l < "$O/sim.30.gaf") GAF records"
ref=$(grep -o "^P	S288C#0#chrXI:[0-9]*-[0-9]*" "$O/g.gfa" | head -1 | cut -f2)
printf 'run\texit\tlast_stderr_line\n' > "$O/z.tsv"
for m in raw length-normalized; do
  rc=0
  { "$BIN" project --gfa "$O/g.gfa" --gaf "$O/sim.30.gaf" --graph-contribution-model "$m" -O "$O/sim.30.$m.proj" -t 1 && \
    "$BIN" genotype cos --graph "$O/g.gfa" --proj "$O/sim.30.$m.proj" --target-path "$ref" --graph-contribution-model "$m" --ploidy 2 --top-n 1 -t 1 > "$O/sim.30.$m.cos.tsv"; } > "$O/sim.30.$m.log" 2>&1 || rc=$?
  printf '%s\t%s\t%s\n' "$m" "$rc" "$(grep -v '^\s*$' "$O/sim.30.$m.log" | tail -1)" >> "$O/z.tsv"
done
cat "$O/z.tsv" >&2
log "end zero coverage"
# genotype-infer on the same pair, with the inputs and settings of genotype-genes 05-impg.sh (k=63 SYNG index, sim.30 pack and GAF).
K=$ROOT/ci-tmp/syncmer-k/k63
printf 'S288C#0#chrXI\t649919\t659919\tchrXI_649919_659919\n' > "$O/target.bed"
rc=0; "$BIN" genotype-infer -a "$K/yeast12-cer.k63.syng" -p "$K/sim.30.pack" --gaf "$K/sim.30.gaf" --target-bed "$O/target.bed" \
  --ploidy 2 --stitch beam --switch-penalty 20 --sequence-files "$PFA" -t 4 -O "$O/sim.30.infer.tsv" > "$O/sim.30.infer.log" 2>&1 || rc=$?
log "genotype-infer exit $rc: $(grep -v '^#' "$O/sim.30.infer.tsv" | cut -f1-8 | head -3 | tr '\n' ' ')"
