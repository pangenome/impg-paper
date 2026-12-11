#!/usr/bin/env bash
# After the COSIGT run on all regions: convert its calls, score them (both scores), and compare per window with impg
# genome-wide genotype-infer (d98a430 = experiments/yeast235 mosaics for sim/sra and posctl/ for pos.*; PR = variants/pr).
# Usage: 10-compare-all.sh   (lambda01, cores 0-31)
set -euxo pipefail
source /mnt/nvme3n1/guarracino/impg-paper/yeast235/scripts/config.sh
G=/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/genotype-check
R=$G/cosigt-runs/all
log "start compare-all: COSIGT $R, exit $(cat "$G/cosigt-all.done")"
[ "$(cat "$G/cosigt-all.done")" = 0 ]
grep -E "Elapsed|Maximum resident" "$R"/time.*.txt >&2
mkdir -p "$R/mosaic"
for s in sim.2 sim.5 sim.10 sim.30 sra.AIS pos.AIS.10 pos.AIS.30 pos.S288C.10 pos.S288C.30; do
  python3 -I "$G/scripts/cosigt_to_mosaic.py" "$R/results" "$s" "$G/scripts/all.bed" "S288C#0#" > "$R/mosaic/$s.tsv" 2> "$R/mosaic/$s.convert.log"
  log "$s: $(grep -c . "$R/mosaic/$s.tsv") COSIGT mosaic rows"
done
bash "$G/scripts/09-score-regions.sh" "$R/scored" "$R/mosaic/SAMPLE.tsv"
# impg d98a430 genome-wide windows of all samples in one windows.tsv
{ head -1 "$ROOT/analysis/yeast12/genotype/score/windows.tsv"; for f in "$ROOT/analysis/yeast12/genotype/score/windows.tsv" "$G/posctl/score/windows.tsv"; do tail -n +2 "$f"; done; } > "$R/impg-d98a430.windows.tsv"
for n in d98a430:$R/impg-d98a430.windows.tsv pr:$G/variants/pr/score/windows.tsv; do
  python3 -I "$G/scripts/agreement.py" "impg_${n%%:*}" "${n#*:}" cosigt "$R/scored/score/windows.tsv" "$R/agreement.${n%%:*}.tsv" > "$R/agreement.${n%%:*}.summary.tsv" 2> "$R/agreement.${n%%:*}.log"
  log "agreement with impg ${n%%:*}: $(cat "$R/agreement.${n%%:*}.log")"
done
log "end compare-all"
