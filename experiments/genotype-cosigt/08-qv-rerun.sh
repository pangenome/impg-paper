#!/usr/bin/env bash
# Re-run genotype_qv.py on the mosaics of finished 07-impg-variants.sh runs (after a change of genotype_qv.py).
# Usage: 08-qv-rerun.sh NAME...   (lambda01, cores 0-31)
set -euxo pipefail
source /mnt/nvme3n1/guarracino/impg-paper/yeast235/scripts/config.sh
G=/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/genotype-check
Y=$ROOT/analysis/yeast12/genotype
for NAME in "$@"; do
  W=$G/variants/$NAME; spec=""
  for s in sim.2 sim.5 sim.10 sim.30 sra.AIS pos.AIS.10 pos.AIS.30 pos.S288C.10 pos.S288C.30; do
    t="BBF#1,BBF#2"; case $s in sra.AIS|pos.AIS.*) t="AIS#1,AIS#2";; pos.S288C.*) t="S288C#0,S288C#0";; esac
    spec+="$s=$W/$s.mosaic.tsv=$t "
  done
  rm -rf "$W/qv"
  timed "$W/steps.tsv" qv.rerun "$G/mamba/envs/qv/bin/python" -I "$G/scripts/genotype_qv.py" "$IMPG" "$Y/eval/aln/alignments.paf" "$Y/eval/eval.impg" "$Y/eval.fa" "$Y/panel.haplotypes.txt" "$W/qv" "$spec" > "$W/qv.log" 2>&1
  log "$NAME: QV re-run done"
done
