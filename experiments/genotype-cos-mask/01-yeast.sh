#!/usr/bin/env bash
# One attempt on yeast: impg genotype cos (graph path) with node-mask rule SPEC on the genotype-genes region graphs and
# their proj_wq projections (impg project --graph-contribution-model length-normalized --weight-queries, 51866e0; the
# projection does not depend on the mask), all 1,053 all-gene regions x 9 samples, then score A (genotype_score.py).
# SPEC = IMPG_COS_MASK of the experimental build (rules joined by '+', "{r}" replaced by the region name), or "-" for a build without the variable (main or
# the final branch, extra options in OPTS). Writes $W/yeast/NAME/<region>/<sample>.cos.tsv, masks.tsv (one row per call:
# nodes, masked, separating nodes, separating kept), A/ (score A) and done.
# Usage: [OPTS="..."] 01-yeast.sh NAME IMPG SPEC GUARD CORES   (lambda01)
set -euxo pipefail
source "$(dirname "$0")/config.sh"
NAME=$1; BIN=$2; SPEC=$3; GUARD=$4; CORES=$5; N=$(taskset -c "$CORES" nproc); O=$W/yeast/$NAME
export BIN SPEC GUARD SAMPLES GG O OPTS="${OPTS:-}"
mkdir -p "$O"; rm -f "$O/done"
log "start yeast $NAME: $BIN ($("$BIN" --version)), IMPG_COS_MASK=$SPEC guard=$GUARD opts='${OPTS:-}', $(wc -l < "$BED") regions, $N lanes on $CORES"
t0=$(date +%s)
cut -f1-3 "$BED" | taskset -c "$CORES" xargs -P "$N" -L 1 bash -c '
  set -euo pipefail; r=$0_$1_$2; g=$GG/graph/all/$r; d=$O/$r; mkdir -p "$d"; [ -f "$g/done" ]
  ref=$(grep -o "^>S288C#0#$0:[0-9]*-[0-9]*" "$g/paths.fa" | head -1 | cut -c2-); [ -n "$ref" ] || { echo "$r: no S288C#0 path" >&2; exit 1; }
  for s in $SAMPLES; do
    if [ ! -s "$g/$s.gaf" ]; then : > "$d/$s.cos.tsv"; echo "$r $s: 0 GAF records, NO_CALL" >&2; continue; fi
    if [ "$SPEC" = - ]; then env -u IMPG_COS_MASK "$BIN" genotype cos --graph "$g/g.gfa" --proj "$g/$s.proj_wq" --target-path "$ref" --ploidy 2 --top-n 1 --graph-contribution-model length-normalized $OPTS -t 1 > "$d/$s.cos.tsv" 2> "$d/$s.cos.log"
    else IMPG_COS_MASK="${SPEC//\{r\}/$r}" IMPG_COS_MASK_GUARD="$GUARD" "$BIN" genotype cos --graph "$g/g.gfa" --proj "$g/$s.proj_wq" --target-path "$ref" --ploidy 2 --top-n 1 --graph-contribution-model length-normalized $OPTS -t 1 > "$d/$s.cos.tsv" 2> "$d/$s.cos.log"; fi
    sed -n "/^EXPMASK/s/^/$r\t$s\t/p" "$d/$s.cos.log"
  done
  echo 0 > "$d/done"' > "$O/masks.tsv"
log "cos done $NAME: $(($(date +%s) - t0)) s wall, $(find "$O" -name "*.cos.tsv" | wc -l) call files, $(wc -l < "$O/masks.tsv") mask rows, $(awk -F"\t" "\$3 == \"EXPMASK_GUARD\"" "$O/masks.tsv" | wc -l) guard rows"
mkdir -p "$O/mosaic"; spec=""
for s in $SAMPLES; do
  python3 -I "$S/07-mosaic.py" "$O" "$BED" "$s" cos > "$O/mosaic/$s.tsv" 2> "$O/mosaic/$s.log"
  log "$NAME $s: $(tail -1 "$O/mosaic/$s.log")"
  spec+="$s=$O/mosaic/$s.tsv=$(truth_of "$s") "
done
taskset -c "$CORES" python3 -I "$G/scripts/genotype_score.py" "$IMPG" "$Y/eval/aln/alignments.paf" "$Y/eval/eval.impg" "$Y/eval.fa" "$Y/panel.haplotypes.txt" "$O/A" "$spec" > "$O/A.log" 2>&1
python3 -I "$S/03-summary.py" "$NAME=$O" >&2
echo 0 > "$O/done"
log "end yeast $NAME"
