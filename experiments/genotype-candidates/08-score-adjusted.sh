#!/usr/bin/env bash
# Score A (genotype_score.py) of COSIGT, impg old (span 0.8, ratio 0) and impg new (0e25462 defaults) on the adjusted regions
# (adjusted.bed), all 9 samples. COSIGT calls are converted with genotype-cosigt/cosigt_to_mosaic.py.
# Usage: 08-score-adjusted.sh   (lambda01)
set -euxo pipefail
source /mnt/nvme3n1/guarracino/impg-paper/yeast235/scripts/config.sh
SK=$ROOT/ci-tmp/syncmer-k; G=$ROOT/ci-tmp/genotype-check; Y=$ROOT/analysis/yeast12/genotype
BED=$SK/scripts/cand-adjusted.bed; O=$SK/regions
mkdir -p "$O/cosigt-adjusted/mosaic"
for s in sim.2 sim.5 sim.10 sim.30 sra.AIS pos.AIS.10 pos.AIS.30 pos.S288C.10 pos.S288C.30; do
  python3 -I "$G/scripts/cosigt_to_mosaic.py" "$O/cosigt-adjusted/results" "$s" "$BED" "S288C#0#" > "$O/cosigt-adjusted/mosaic/$s.tsv" 2> "$O/cosigt-adjusted/mosaic/$s.log"
  log "$s: $(tail -1 "$O/cosigt-adjusted/mosaic/$s.log")"
done
for tool in cosigt-adjusted/mosaic/SAMPLE.tsv impg-old/SAMPLE.mosaic.tsv impg-new/SAMPLE.mosaic.tsv; do
  n=${tool%%/*}; spec=""
  for s in sim.2 sim.5 sim.10 sim.30 sra.AIS pos.AIS.10 pos.AIS.30 pos.S288C.10 pos.S288C.30; do
    t="BBF#1,BBF#2"; case $s in sra.AIS|pos.AIS.*) t="AIS#1,AIS#2";; pos.S288C.*) t="S288C#0,S288C#0";; esac
    m=$O/${tool//SAMPLE/$s}; [ -s "$m" ] || { log "$n $s: empty mosaic $m (no call in both regions)"; }
    spec+="$s=$m=$t "
  done
  python3 -I "$G/scripts/genotype_score.py" "$IMPG" "$Y/eval/aln/alignments.paf" "$Y/eval/eval.impg" "$Y/eval.fa" "$Y/panel.haplotypes.txt" "$O/score-$n" "$spec" > "$O/score-$n.log" 2>&1
  log "$n scored"
done
