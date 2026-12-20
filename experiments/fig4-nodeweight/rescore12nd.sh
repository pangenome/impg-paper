#!/usr/bin/env bash
# Score the 22ea631 runs (run.sh: none, sqrt-idf; variants.sh: 0, a, b, ab) against the truth of the draft Fig. 4 (analysis/yeast12nd:
# eval alignment of impg e1aad21, index and score with impg d98a430, as yeast12nd/genotype/impg_commit.e1aad21.txt), the same reads,
# packs and partitions (md5 checked by the caller). Output: DIR/score12nd/. lambda01, cores 64-127.
set -euxo pipefail
source /mnt/nvme3n1/guarracino/impg-paper/yeast235/scripts/config.sh
IMPG0=$ROOT/impg-d98a430/target/release/impg; G=$ROOT/analysis/yeast12nd/genotype; W=$ROOT/analysis/yeast12/genotype-22ea631
SAMPLES="sim.2 sim.5 sim.10 sim.30 sra.AIS"
for d in $W/none $W/sqrt-idf $W/variants/0 $W/variants/a $W/variants/b $W/variants/ab; do
  python3 -I "$HERE/genotype_score.py" "$IMPG0" "$G/eval/aln/alignments.paf" "$G/eval/eval.impg" "$G/eval.fa" "$G/panel.haplotypes.txt" "$d/score12nd" \
    "$(for s in $SAMPLES; do t="$HELDOUT#1,$HELDOUT#2"; [ "${s%%.*}" = sra ] && t="$SRA_STRAIN#1,$SRA_STRAIN#2"; printf '%s=%s=%s ' "$s" "$d/$s.mosaic.tsv" "$t"; done)" > "$d/score12nd.log" 2>&1
  log "$d: $(cut -f1,14 "$d/score12nd/summary.tsv" | tail -n +2 | tr '\n' ' ')"
done
log "yeast12nd draft (a39d01a): $(cut -f1,14 "$G/score/summary.tsv" | tail -n +2 | tr '\n' ' ')"
