#!/usr/bin/env bash
# Masked nodes and call of impg genotype cos on the two sim.5 example windows of genotype-candidates, for one rule.
# Usage: 04-examples.sh IMPG_BINARY RULE SPAN RATIO OUT_PREFIX   (lambda01)
set -euxo pipefail
source /mnt/nvme3n1/guarracino/impg-paper/yeast235/scripts/config.sh
BIN=$1; RULE=$2; SPAN=$3; RATIO=$4; OUT=$5
K=$ROOT/ci-tmp/syncmer-k/k63
export IMPG_MASK_RULE=$RULE
for r in 'S288C#0#chrXII:100181-167869' 'S288C#0#chrXV:900134-970224'; do
  f=$OUT.${r//[#:]/_}
  "$BIN" genotype cos -a "$K/yeast12-cer.k63.syng" -p "$K/sim.5.pack" -r "$r" --ploidy 2 --top-n 1 --min-span-fraction "$SPAN" --min-anchor-ratio "$RATIO" --emit-report "$f.report.tsv" -t 1 > "$f.cos.tsv" 2> "$f.cos.log"
  log "rule $RULE span $SPAN ratio $RATIO $r: $(grep -E '^#(candidates|shared_nodes_masked)' "$f.cos.tsv" | tr '\n\t' '  ')call $(awk -F'\t' '!/^#/ {print $9, $4; exit}' "$f.cos.tsv")"
done
