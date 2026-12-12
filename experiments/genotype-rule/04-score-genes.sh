#!/usr/bin/env bash
# Score A (genotype_score.py) and the COSIGT-defined QV (cosigt_qv.py) of several tools on one gene region set, all 9
# samples, as genotype-genes/06-score.sh does it, reading its merged COSIGT results and flipped truth FASTAs (read only).
# TOOL=PATTERN: an impg mosaic with SAMPLE in place of the sample name, or 'cosigt' (genotype-genes COSIGT calls).
# Writes $R/score/SET.TAG/A.TOOL/{summary,windows}.tsv and $R/score/SET.TAG/B/qv_{summary,regions}.tsv.
# A_ONLY=1 in the environment: score A only (before COSIGT truth graphs exist).
# Usage: 04-score-genes.sh SET TAG TOOL=PATTERN...
set -euxo pipefail
source "$(dirname "$0")/config.sh"
SET=$1; TAG=$2; shift 2
O=$R/score/$SET.$TAG; M=$GG/cosigt-runs/$SET.merged; BED=$GG/regions/$SET.refined.bed; F=$GG/score/$SET/B/flipped
EDLIB=$G/containers/edlib_1.2.7.sif
mkdir -p "$O/B"
log "start score $SET.$TAG: tools $*, regions $BED ($(wc -l < "$BED")), A_ONLY=${A_ONLY:-0}"
qspec=""
for tp in "$@"; do
  t=${tp%%=*}; p=${tp#*=}; spec=""
  for s in $SAMPLES; do
    if [ "$p" = cosigt ]; then m=$GG/score/$SET/mosaic/cosigt.$s.tsv; qspec+="$t=$s=cosigt:$M/geno/results "; else m=${p//SAMPLE/$s}; qspec+="$t=$s=$m "; fi
    [ -s "$m" ] || { log "empty mosaic $m"; exit 1; }
    spec+="$s=$m=$(truth_of "$s") "
  done
  timed "$O/steps.tsv" "scoreA.$t" taskset -c "$CORES" python3 -I "$G/scripts/genotype_score.py" "$IMPG" "$Y/eval/aln/alignments.paf" "$Y/eval/eval.impg" "$Y/eval.fa" "$Y/panel.haplotypes.txt" "$O/A.$t" "$spec" > "$O/A.$t.log" 2>&1
  log "score A $t: $(awk -F'\t' 'NR > 1 {printf "%s %s/%s %s; ", $1, $7, $6, $13}' "$O/A.$t/summary.tsv")"
done
[ "${A_ONLY:-0}" = 1 ] && { log "end score $SET.$TAG (score A only)"; exit 0; }
log "flipped truth FASTAs: $(ls "$F"/*.flipped.fasta | wc -l)"
timed "$O/steps.tsv" B.prepare python3 -I "$G/scripts/cosigt_qv.py" prepare "$F" "$M/geno/results" "$BED" "$PFA" "$O/B" $qspec 2> "$O/B/prepare.log"
N=$(taskset -c "$CORES" nproc)
timed "$O/steps.tsv" B.compute_qv taskset -c "$CORES" apptainer exec -B "$GG" -B "$R" "$EDLIB" bash -c "set -euo pipefail; xargs -P $N -L 1 sh -c 'q=\$(/opt/compute_qv \"\$0\" \"\$1\"); printf \"%s\t%s\t%s\n\" \"\$0\" \"\$1\" \"\$q\"' < '$O/B/pairs.tsv' > '$O/B/qv.tsv'"
[ "$(wc -l < "$O/B/qv.tsv")" = "$(wc -l < "$O/B/pairs.tsv")" ] || { log "qv.tsv has $(wc -l < "$O/B/qv.tsv") rows for $(wc -l < "$O/B/pairs.tsv") pairs"; exit 1; }
timed "$O/steps.tsv" B.assemble python3 -I "$G/scripts/cosigt_qv.py" assemble "$O/B" 2> "$O/B/assemble.log"
column -t "$O/B/qv_summary.tsv" >&2
log "end score $SET.$TAG"
