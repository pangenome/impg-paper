#!/usr/bin/env bash
# COSIGT on the same windows: convert the calls of the 284-region COSIGT run (genotype-check/cosigt-runs/all, read only) to
# mosaics, score A with genotype_score.py into genotype-mask/cosigt/, and compare per window with each impg run
# (agreement.py; windows matched by reference interval).
# Usage: 06-cosigt.sh NAME=RUN_DIR...   (lambda01)
set -euxo pipefail
source /mnt/nvme3n1/guarracino/impg-paper/yeast235/scripts/config.sh
G=$ROOT/ci-tmp/genotype-check
R=$G/cosigt-runs/all
O=$ROOT/ci-tmp/genotype-mask/cosigt
Y=$ROOT/analysis/yeast12/genotype
mkdir -p "$O/mosaic"
log "start: COSIGT results $R/results, regions $G/scripts/all.bed"
if [ ! -s "$O/score/windows.tsv" ]; then
  spec=""
  for s in sim.2 sim.5 sim.10 sim.30 sra.AIS pos.AIS.10 pos.AIS.30 pos.S288C.10 pos.S288C.30; do
    python3 -I "$G/scripts/cosigt_to_mosaic.py" "$R/results" "$s" "$G/scripts/all.bed" "S288C#0#" > "$O/mosaic/$s.tsv" 2> "$O/mosaic/$s.convert.log"
    log "$s: $(tail -1 "$O/mosaic/$s.convert.log")"
    t="BBF#1,BBF#2"; case $s in sra.AIS|pos.AIS.*) t="AIS#1,AIS#2";; pos.S288C.*) t="S288C#0,S288C#0";; esac
    spec+="$s=$O/mosaic/$s.tsv=$t "
  done
  timed "$O/steps.tsv" score python3 -I "$G/scripts/genotype_score.py" "$IMPG" "$Y/eval/aln/alignments.paf" "$Y/eval/eval.impg" "$Y/eval.fa" "$Y/panel.haplotypes.txt" "$O/score" "$spec" > "$O/score.log" 2>&1
fi
for x in "$@"; do
  n=${x%%=*}; d=${x#*=}
  python3 -I "$G/scripts/agreement.py" impg "$d/score/windows.tsv" cosigt "$O/score/windows.tsv" "$O/agreement.$n.tsv" > "$O/agreement.$n.summary.tsv" 2> "$O/agreement.$n.log"
  log "$n: $(cat "$O/agreement.$n.log")"
done
log "end"
